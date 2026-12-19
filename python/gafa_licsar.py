#!/usr/bin/env python

import h5py
import rasterio
import datetime as dt
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import datetime,timedelta,timezone
from pathlib import Path
import re
import json
import numpy as np
import sys, os, subprocess, shutil
# import glob
import shlex
import threading
import time
# import xarray as xr
import s1data as s1
from LiCSAR_misc import grep1line
import LiCSquery as lq
import s1data
import orbit_lib
import zipfile
import gafa
from gdar.base.raster import Collection, DataRaster
# GAFA functionality
from gafa.processor import focus_s1_tops_products, get_s1_raw_reader
from gafa.io.gafa.reader import reader as read_gafa
from download_s1_aux import (
    choose_aux_product,
    download_file,
    ensure_safe_dir,
    list_aux_products,
    parse_product_or_date,
)
import LiCSquery as lq

AUX_DOWNLOAD_LOCK = threading.Lock()
AUTO_XFER_SERVER = object()
XFER_SERVERS = (
    "xfer-vm-01.jasmin.ac.uk",
    "xfer-vm-03.jasmin.ac.uk",
    "xfer-ph-01.jasmin.ac.uk",
)


def link_or_copy_file(src, dst_dir):
    src = Path(src)
    dst = dst_dir / src.name

    if dst.exists():
        print(f"  - exists: {dst.name}")
        return dst

    try:
        os.symlink(src, dst)
        print(f"  - linked: {dst.name}")
    except OSError:
        shutil.copy2(src, dst)
        print(f"  - copied: {dst.name}")

    return dst


def _raw_download_dir(frame_dir, acquisition_date=None):
    """Choose the shared RAW download directory, or the frame RAW directory."""
    licsar_slc = os.environ.get("LiCSAR_SLC")
    if not licsar_slc:
        raw_dir = frame_dir / "RAW"
        if acquisition_date is not None:
            raw_dir /= acquisition_date
        return raw_dir, False

    xfcpath = os.environ.get("XFCPATH")
    if xfcpath and Path(xfcpath).is_dir():
        return (Path(xfcpath) / "RAW").resolve(), True
    return (Path(licsar_slc).parent / "RAW").resolve(), True


def _find_xfer_server():
    """Return the first accessible transfer host, or None when none is reachable."""
    ssh_options = [
        "-A",
        "-o", "UserKnownHostsFile=/dev/null",
        "-o", "StrictHostKeyChecking=no",
    ]
    for server in XFER_SERVERS:
        try:
            result = subprocess.run(
                ["ssh", *ssh_options, server, "true"],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=10,
                check=False,
            )
        except (OSError, subprocess.TimeoutExpired):
            continue
        if result.returncode == 0:
            return server
    return None


def _select_monthly_epochs(epochs):
    """Select the available epoch closest to the 15th of each year-month."""
    epochs_by_month = {}
    for epoch in epochs:
        epoch_date = epoch if isinstance(epoch, dt.date) else dt.datetime.strptime(
            str(epoch), "%Y%m%d"
        ).date()
        epochs_by_month.setdefault((epoch_date.year, epoch_date.month), []).append(epoch_date)

    return [
        min(month_epochs, key=lambda date: (abs(date.day - 15), date))
        .strftime("%Y%m%d")
        for _, month_epochs in sorted(epochs_by_month.items())
    ]


def _is_valid_raw_zip(zip_file):
    """Use 7za's archive listing check to validate a downloaded RAW archive."""
    seven_zip = shutil.which("7za")
    if seven_zip is None:
        raise FileNotFoundError("7za is required to validate downloaded RAW zip files.")
    result = subprocess.run(
        [seven_zip, "l", str(zip_file)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return result.returncode == 0


def identify_raw_covering_slc(slcfile, rawfiles):
    ''' Helper function to identify which of the raw files cover given slc file

    Args:
        slcfile: slc file identifier, e.g.
        rawfiles: list of raw filenames, e.g. [

    Returns:
        raw file id that covers the given slcfile

    Note, useful functions:
    slcs = s1.get_images_for_frame('002A_16128_292828', s1.dt.date(2026,3,6), s1.dt.date(2026,3,7), prodType='SLC', asf = False)
    raws = s1.get_images_for_frame('002A_16128_292828', s1.dt.date(2026,3,6), s1.dt.date(2026,3,7), prodType='RAW', asf = False)
    '''
    t1slc, t2slc = get_dates_from_filename(slcfile)
    t1slc = t1slc + dt.timedelta(seconds=4)  # add tolerance
    t2slc = t2slc - dt.timedelta(seconds=4) # add tolerance
    for rawfile in rawfiles:
        t1, t2 = get_dates_from_filename(rawfile)
        if (t1 <= t1slc and t2 >= t2slc):
            return rawfile # full coverage
    print('None of the raw files cover this SLC')
    return None


def identify_raw_covering_slcs(slcfiles, rawfiles):
    """
    Identify the de-duplicated RAW products needed to cover the given SLC files.
    """
    raw_covers = []
    seen = set()
    for slcfile in slcfiles:
        raw_cover = identify_raw_covering_slc(slcfile, rawfiles)
        print(f"  - {Path(str(slcfile)).name}")
        print(f"    covered by: {raw_cover}")
        if raw_cover is None or raw_cover in seen:
            continue
        raw_covers.append(raw_cover)
        seen.add(raw_cover)
    return raw_covers


def get_required_raw_products(frame, acquisition_date):
    """Return RAW product names needed to cover the epoch's known SLC products."""
    rawfiles = s1data.get_images_for_frame(
        frame,
        acquisition_date,
        acquisition_date,
        prodType="RAW",
        asf=False,
        outAspd=True,
    )
    if rawfiles is False or rawfiles is None or rawfiles.empty:
        return []

    start_dt = dt.datetime.strptime(acquisition_date, "%Y%m%d")
    slcfiles = lq.get_frame_files_date(frame, start_dt, True)
    if slcfiles is False or slcfiles is None or len(slcfiles) == 0:
        slcfiles = s1.get_images_for_frame(
            frame,
            acquisition_date,
            acquisition_date,
            prodType="SLC",
            asf=False,
        )
    if slcfiles is False or slcfiles is None or len(slcfiles) == 0:
        return []

    required_raw_products = []
    for slcfile in slcfiles:
        raw_product = identify_raw_covering_slc(slcfile, rawfiles["title"].values)
        if raw_product is None:
            return []
        if raw_product not in required_raw_products:
            required_raw_products.append(raw_product)
    return required_raw_products


def get_dates_from_filename(filename):
    ''' Helper function to get t1 and t2 from given S1 filename

    Args:
        filename:  filename, e.g. 'S1A_IW_RAW__0SDV_20250324T233145_20250324T233217_058453_073AF4_530B'

    Returns:
        t1, t2:  dt.datetime
    '''
    t1, t2 = filename.split('_')[5:7]
    t1 = dt.datetime.strptime(t1, "%Y%m%dT%H%M%S")
    t2 = dt.datetime.strptime(t2, "%Y%m%dT%H%M%S")
    return t1, t2


''' Following functionality was developed by Muhammet Nergizci, an extremely talented PhD student. R.I.P. 2026
'''
### FOCUSING


def print_section(title):
    print()
    print(f"-- {title} --")


def print_items(items):
    for item in items:
        print(f"  - {item}")


def read_gafa_slc(path) -> DataRaster:
    """
    Function that provides a reader for a folder of focused bursts in NetCDF format.
    """
    match path.stem[4:6]:
        case "IW":
            swaths = ["IW1", "IW2", "IW3"]
        case "EW":
            swaths = ["EW1","EW2","EW3","EW4","EW5"]
    pols = [path.stem[15]]
    r = {}
    for sw in swaths:
        s = {}
        for p in pols:
            fslc_gafa = sorted([f for f in path.glob(f"**/*{sw}-{p}*.nc")])
            b = []
            for f in fslc_gafa:
                b.append(read_gafa(f))
            if len(b) != 0:
                s[p] = b
        if len(s) != 0:
            r[sw] = s
    return Collection(r) if len(r) > 0 else None


def multilook(d, my: int, mx: int, y0: int = 0, x0: int = 0):
    """
    Boxcar multilook filter with factors (my, mx).
    """
    ny, nx = d.shape[0] - y0, d.shape[1] - x0
    ly, lx = ny // my, nx // mx
    ky, kx = ly * my, lx * mx
    return np.mean(
        np.mean(d[y0 : y0 + ky, x0 : x0 + kx].reshape(ly, my, lx, mx), axis=-1), axis=-2
    )


def extract_safe_products(date_dir):
    """Extract RAW zip files in date_dir when the matching .SAFE folder is missing."""
    for zip_file in sorted(date_dir.glob("S1*_RAW_*.zip")):
        safe_dir = date_dir / zip_file.with_suffix(".SAFE").name
        if safe_dir.exists():
            print(f"  - exists: {safe_dir.name}")
            continue
        print(f"  - extracting: {zip_file.name}")
        with zipfile.ZipFile(zip_file) as zf:
            zf.extractall(date_dir)


def collect_raw_products(date_dir):
    """Return the SAFE products available for one acquisition date."""
    return sorted(date_dir.glob("S1*_RAW_*.SAFE"))


def focus_date(
    acquisition_date,
    frame,
    frame_dir,
    config,
    custom_config,
    extract_zips,
    overwrite,
    output_suffix,
    convert_to_gamma_output
):
    print("=" * 80)
    print(f"Focusing frame {frame} for {acquisition_date}")
    print("=" * 80)

    date_dir = frame_dir / 'RAW' / acquisition_date
    if not date_dir.exists():
        raise FileNotFoundError(f"RAW date directory does not exist: {date_dir}")

    if extract_zips:
        print_section(f"Extract RAW zip files -> {date_dir}")
        extract_safe_products(date_dir)

    raw_products = collect_raw_products(date_dir)
    if not raw_products:
        raise RuntimeError(f"No RAW .SAFE products found in {date_dir}")

    print_section(f"RAW products selected ({len(raw_products)})")
    for raw_product in raw_products:
        print(f"  - {raw_product.name}")

    print_section(f"GAFA output -> {date_dir}")
    focus_s1_tops_products(
        raw_products,
        config,
        date_dir,
        custom_config=custom_config,
        overwrite=overwrite,
        verbose=True,
        timing=True,
        output_suffix=output_suffix,
    )
    if convert_to_gamma_output:
        slc_fldname = frame_dir / 'SLC' / acquisition_date
        slc_fldname.mkdir(parents=True, exist_ok=True)
        gafa_fldname = next(date_dir.glob('GAF*'), None)
        if gafa_fldname is None:
            raise FileNotFoundError(f"No GAFA output directory found in {date_dir}")
        convert_to_gamma(gafa_fldname, slc_fldname)


def convert_to_gamma(gafa_out_dir,
                     slc_out_dir,
                     to_scomplex = True):
    slc_out_dir = Path(slc_out_dir)
    subprocess.run(
        ["par_S1_GAFA_SLC", str(gafa_out_dir)],
        cwd=slc_out_dir,
        check=True,
    )

    output_pattern = re.compile(
        r"^(?P<date>\d{8})\.(?:vv|vh|hh|hv)\."
        r"(?P<swath>iw[123])\.slc(?P<suffix>\.par|\.tops_par)?$",
        re.IGNORECASE,
    )
    for output_file in slc_out_dir.iterdir():
        match = output_pattern.fullmatch(output_file.name)
        if not match or not output_file.is_file():
            continue
        suffix = match.group("suffix") or ""
        if suffix.lower() == ".tops_par":
            suffix = ".TOPS_par"
        renamed_file = slc_out_dir / (
            f"{match.group('date')}.{match.group('swath').upper()}.slc{suffix}"
        )
        if renamed_file.exists():
            raise FileExistsError(f"Cannot rename {output_file} to existing file {renamed_file}")
        output_file.rename(renamed_file)
    if to_scomplex:
        print('converting to SCOMPLEX')
        subprocess.run(
            ["convert2Xcomplex.sh", str(slc_out_dir), 'SCOMPLEX'],
            cwd=os.path.realpath(slc_out_dir / '..' / '..'),
            check=True,
        )
    return True


def submit_focus_jobs_slurm(
    dates,
    frame,
    frame_dir,
    config,
    custom_config,
    extract_zips,
    overwrite,
    output_suffix,
    convert_to_gamma_output,
    walltime="03:00:00",
    memory_per_cpu="16384M",
    account="nceo_geohazards",
    partition="standard",
    qos="standard",
):
    """Create one focus task script per epoch and submit them as a SLURM array."""
    if not dates:
        print("No epochs to submit for focusing.")
        return None

    frame_dir = Path(frame_dir).resolve()
    scripts_dir = frame_dir / "job_scripts"
    logs_dir = frame_dir / "log"
    scripts_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    module_dir = Path(__file__).resolve().parent
    for task_id, acquisition_date in enumerate(dates, start=1):
        task_arguments = {
            "acquisition_date": acquisition_date,
            "frame": frame,
            "frame_dir": str(frame_dir),
            "config": str(config),
            "custom_config": custom_config,
            "extract_zips": extract_zips,
            "overwrite": overwrite,
            "output_suffix": output_suffix,
            "convert_to_gamma_output": convert_to_gamma_output,
        }
        serialized_arguments = json.dumps(task_arguments)
        python_command = (
            "import json,sys; from pathlib import Path; "
            f"sys.path.insert(0, {str(module_dir)!r}); "
            "from gafa_licsar import focus_date; "
            f"arguments=json.loads({serialized_arguments!r}); "
            "arguments['frame_dir']=Path(arguments['frame_dir']); "
            "focus_date(**arguments)"
        )
        task_script = scripts_dir / f"focus.job.{task_id}.sh"
        task_script.write_text(
            "#!/bin/bash\n"
            "set -e\n"
            f"exec {shlex.quote(sys.executable)} -c {shlex.quote(python_command)}\n"
        )
        task_script.chmod(0o755)

    array_script = scripts_dir / "focus_jobs.sh"
    array_script.write_text(
        "#!/bin/bash\n"
        f"#SBATCH --job-name={frame}.focus.{len(dates)}\n"
        f"#SBATCH --time={walltime}\n"
        f"#SBATCH --account={account}\n"
        f"#SBATCH --partition={partition}\n"
        f"#SBATCH --qos={qos}\n"
        "#SBATCH --output=log/focus.%A.%a.out\n"
        "#SBATCH --error=log/focus.%A.%a.err\n"
        f"#SBATCH --array=1-{len(dates)}\n"
        f"#SBATCH --mem-per-cpu={memory_per_cpu}\n"
        "set -e\n"
        f"cd {shlex.quote(str(frame_dir))}\n"
        'exec "job_scripts/focus.job.${SLURM_ARRAY_TASK_ID}.sh"\n'
    )
    array_script.chmod(0o755)

    result = subprocess.run(
        ["sbatch", "--parsable", str(array_script)],
        cwd=str(frame_dir),
        check=True,
        capture_output=True,
        text=True,
    )
    job_id = result.stdout.strip().split(";", 1)[0]
    print(f"Submitted {len(dates)} focusing tasks as SLURM job {job_id}")
    return job_id


def download_date(
    acquisition_date,
    frame,
    frame_dir,
    aux_dir = "/gws/ssde/j25a/nceo_geohazards/vol1/S1_AUX",
    download_aux = True,
    aux_types = ["INS", "CAL"],
    keep_aux_zip = False,
    download_orbits = True, # or link
    orbit_producttype = "POEORB",
    xfer_server = AUTO_XFER_SERVER,
    raw_download_dir = None,
    raw_products_to_download = None,
    footprint_override = None
):
    print("=" * 80)
    print(f"Processing frame {frame} for {acquisition_date}")
    print("=" * 80)
    date_dir = frame_dir / 'RAW' / acquisition_date
    date_dir.mkdir(parents=True, exist_ok=True)
    if raw_download_dir is None:
        raw_download_dir, shared_download_dir = _raw_download_dir(frame_dir, acquisition_date)
    else:
        shared_download_dir = Path(raw_download_dir).resolve() != date_dir.resolve()
    raw_download_dir = Path(raw_download_dir)
    raw_download_dir.mkdir(parents=True, exist_ok=True)
    if xfer_server is AUTO_XFER_SERVER:
        xfer_server = (
            _find_xfer_server()
            if shared_download_dir and os.environ.get("LiCSAR_SLC")
            else None
        )
    aux_dir = Path(aux_dir)
    aux_dir.mkdir(parents=True, exist_ok=True)
    # --------------------------------------------------
    # Get RAW product table for this acquisition date
    # --------------------------------------------------
    rawfiles = s1data.get_images_for_frame(
        frame,
        acquisition_date,
        acquisition_date,
        prodType="RAW",
        asf=False,
        outAspd=True,
        footprint_override = footprint_override
    )
    if rawfiles is False or rawfiles is None or rawfiles.empty:
        print(f"WARNING: no RAW products found in CDSE for {frame}/{acquisition_date}; skipping.")
        return False

    print_section(f"RAW products found ({len(rawfiles)})")
    print_items(rawfiles["title"])

    # --------------------------------------------------
    # Get SLC products for the same frame/date
    # --------------------------------------------------
    start_dt = dt.datetime.strptime(acquisition_date, "%Y%m%d")
    slcfiles = lq.get_frame_files_date(frame, start_dt, True)
    if not slcfiles:
        print('WARNING - no SLC files in LiCSInfo DB for '+str(start_dt))
        # try from cdse:
        slcfiles = s1.get_images_for_frame(frame, acquisition_date, acquisition_date, prodType='SLC', asf = False)

    if slcfiles is False or slcfiles is None or len(slcfiles) == 0:
        print(f"WARNING: no SLC products found for {frame}/{acquisition_date}; skipping.")
        return False

    print_section(f"SLC coverage ({len(slcfiles)} SLC files)")
    covered_raw_products = identify_raw_covering_slcs(slcfiles, rawfiles['title'].values)

    if not covered_raw_products:
        print(f"WARNING: no RAW products cover SLCs for {frame}/{acquisition_date}; skipping.")
        return False

    if raw_products_to_download is not None:
        requested_products = {Path(name).name.removesuffix(".zip") for name in raw_products_to_download}
        covered_raw_products = [
            product for product in covered_raw_products
            if Path(str(product).strip()).name.removesuffix(".zip") in requested_products
        ]
        if not covered_raw_products:
            print(f"WARNING: requested RAW products no longer match {frame}/{acquisition_date}.")
            return []

    print_section(f"RAW products selected ({len(covered_raw_products)})")
    print_items(covered_raw_products)

    # --------------------------------------------------
    # Download Sentinel-1 AUX files needed by GAFA
    # --------------------------------------------------
    with AUX_DOWNLOAD_LOCK:
        if download_aux:
            print_section("AUX files")
            aux_catalogs = {aux_type: list_aux_products(aux_type) for aux_type in aux_types}
            selected_aux = {}
            for product in covered_raw_products:
                product = str(product).strip()
                if not product:
                    continue

                platform, acquisition_time = parse_product_or_date(product, None, None)
                for aux_type in aux_types:
                    aux_product = choose_aux_product(
                        aux_catalogs[aux_type],
                        platform,
                        acquisition_time,
                        aux_type,
                    )
                    selected_aux[(aux_type, aux_product.name)] = aux_product

            for (aux_type, _), aux_product in sorted(selected_aux.items()):
                zip_file = aux_dir / f"{aux_product.name}.SAFE.zip"
                print(
                    f"  - AUX_{aux_type}: {aux_product.name} "
                    f"(valid from {aux_product.validity_start:%Y%m%dT%H%M%S})"
                )
                download_file(aux_product.download_url, zip_file)
                ensure_safe_dir(zip_file, aux_dir)
                if not keep_aux_zip:
                    zip_file.unlink(missing_ok=True)

        # --------------------------------------------------
        # Link Sentinel-1 orbit files - needed by GAFA to reside in the aux_dir..
        # --------------------------------------------------
        if download_orbits:
            print_section("Orbit files")
            if orbit_lib is None:
                raise ImportError("download_orbits=True, but orbit_lib could not be imported.")

            selected_orbits = set()
            for product in covered_raw_products:
                product = str(product).strip()
                if not product:
                    continue

                platform, acquisition_time = parse_product_or_date(product, None, None)
                acquisition_time = acquisition_time.replace(tzinfo=timezone.utc)
                orbit_list = orbit_lib.get_orbit_filenames_for_datetime(
                    acquisition_time,
                    producttype=orbit_producttype,
                    s1ab=platform,
                )

                for orbit_file in orbit_list:
                    selected_orbits.add(orbit_file)

            for orbit_file in sorted(selected_orbits):
                link_or_copy_file(orbit_file, aux_dir)

    # --------------------------------------------------
    # Download each RAW product into date_dir
    # --------------------------------------------------
    print_section(f"RAW zip downloads -> {raw_download_dir}")
    corrupt_files = []
    for product in covered_raw_products:
        product = str(product).strip()

        if not product:
            continue

        if product.endswith(".zip"):
            zip_name = product
        else:
            zip_name = product + ".zip"

        out_file = raw_download_dir / zip_name

        if out_file.exists():
            if _is_valid_raw_zip(out_file):
                print(f"  - exists and is valid: {zip_name}")
            else:
                print(f"  - corrupt existing archive, removing: {zip_name}")
                out_file.unlink()

        if not out_file.exists():
            download_started = time.perf_counter()
            try:
                if xfer_server:
                    wget_cdse_path = shutil.which("wget_cdse")
                    if wget_cdse_path is None:
                        raise FileNotFoundError(
                            "Could not locate wget_cdse in the local PATH to invoke it "
                            "by absolute path on the transfer server."
                        )
                    wget_cdse_path = str(Path(wget_cdse_path).resolve())
                    remote_command = (
                        f"cd {shlex.quote(str(raw_download_dir))} && "
                        f"{shlex.quote(wget_cdse_path)} {shlex.quote(zip_name)}"
                    )
                    subprocess.run(
                        [
                            "ssh",
                            "-A",
                            "-o", "UserKnownHostsFile=/dev/null",
                            "-o", "StrictHostKeyChecking=no",
                            xfer_server,
                            remote_command,
                        ],
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                        check=True,
                    )
                else:
                    subprocess.run(
                        ["wget_cdse", zip_name],
                        cwd=str(raw_download_dir),
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                        check=True,
                    )
            except subprocess.CalledProcessError as e:
                elapsed = time.perf_counter() - download_started
                print(f"FAILED: {zip_name} (download time: {elapsed:.1f} seconds)")
                print(f"Return code: {e.returncode}")
                if out_file.exists():
                    out_file.unlink()
                corrupt_files.append(zip_name)
                continue
            elapsed = time.perf_counter() - download_started
            if out_file.exists() and _is_valid_raw_zip(out_file):
                print(f"Downloaded valid {zip_name} in {elapsed:.1f} seconds")
            else:
                print(f"Corrupt or incomplete archive: {zip_name} (download time: {elapsed:.1f} seconds)")
                out_file.unlink(missing_ok=True)
                corrupt_files.append(zip_name)

        if shared_download_dir:
            frame_raw_file = date_dir / zip_name
            if zip_name in corrupt_files:
                if frame_raw_file.is_symlink():
                    frame_raw_file.unlink()
                continue
            if not os.path.lexists(frame_raw_file):
                if not out_file.is_file():
                    raise FileNotFoundError(
                        f"Downloaded RAW file is not accessible locally: {out_file}"
                    )
                os.symlink(out_file.resolve(), frame_raw_file)
                print(f"  - linked to frame RAW: {frame_raw_file}")
    return corrupt_files


def process_frame_daterange(frame,
                            startdate = dt.date(2026,1,1), enddate = dt.date(2026,2,1),
                            normal_focusing = False, overwrite = False,
                            perform_download = False, perform_focusing = False,
                            convert_to_gamma_after_focusing = True, nproc = 1,
                            test_monthlies = False, send2slurm = False,
                            subset = None):
    ''' This will focus raw files for given frame, at given date range.
    The processing will be performed in $BATCH_CACHE_DIR/shacs/$frame
    normal_focusing: if True, it will perform ordinary focusing (not extended bursts)
    perform_download: if True, it will autodownload RAW files and AUX files
    perform_focusing: if False, it will not perform focusing (useful if only download is needed)
    convert_to_gamma_after_focusing: doesn't do anything if perform_focusing is False
    nproc: number of acquisitions to focus in parallel
    test_monthlies: for Elgan's test, we will select only one epoch per each month
    send2slurm: if True, it would use parallel processes via SLURM
    subset: list of min/max lon/lat values to be used to select bursts from the frame
    '''
    # get epochs to process
    dates = s1.get_epochs_for_frame(frame, startdate, enddate)
    if test_monthlies:
        print('Selecting one epoch per each month')
        dates = _select_monthly_epochs(dates)
    print('\n Selected epochs are: ')
    print(dates)
    # get reference height
    metafile = os.path.join(os.environ['LiCSAR_public'],str(int(frame[:3])),frame,'metadata', 'metadata.txt')
    try:
        refhei = float(grep1line('avg_height',metafile).split('=')[1])
    except:
        print('WARNING: error loading avg height from metafile - setting ref hei to 100 m')
        refhei = 100.0
    # dates = ["20250324", "20250405"]
    batchdir = Path(os.environ["BATCH_CACHE_DIR"])
    # raw_root = Path(f"{batchdir}/ESBOI_02062026")
    shacsdir = batchdir / 'shacs'
    if not shacsdir.exists():
        shacsdir.mkdir()
    frame_dir = shacsdir / frame
    if not frame_dir.exists():
        frame_dir.mkdir()
    if not overwrite:
        # if exists in SLC already, do not download:
        dates2 = []
        for acquisition_date in dates:
            fldname = frame_dir / 'SLC' / acquisition_date
            if fldname.exists():
                print(acquisition_date+' exists in SLC folder. Skipping')
            else:
                dates2.append(acquisition_date)
        dates = dates2
    dates.sort()
    if perform_download:
        general_raw_dir, shared_download_dir = _raw_download_dir(frame_dir)
        xfer_server = _find_xfer_server() if shared_download_dir else None
        if xfer_server:
            print(f"Downloading RAW products via {xfer_server} to {general_raw_dir}")
        elif shared_download_dir:
            print(f"No transfer host available; downloading RAW products locally to {general_raw_dir}")
        retry_requests = {}
        footprint = None
        if subset:
            minlon, maxlon, minlat, maxlat = subset
            footprint = (
                f"POLYGON(({minlon} {minlat}, {maxlon} {minlat}, "
                f"{maxlon} {maxlat}, {minlon} {maxlat}, {minlon} {minlat}))"
            )
        def download_one(acquisition_date, raw_products_to_download=None):
            return download_date(
                acquisition_date,
                frame,
                frame_dir,
                xfer_server=xfer_server,
                raw_download_dir=_raw_download_dir(frame_dir, acquisition_date)[0],
                raw_products_to_download=raw_products_to_download,
                footprint_override=footprint
            )
        def record_download_result(acquisition_date, future_or_result):
            try:
                if callable(future_or_result):
                    corrupt_files = future_or_result()
                elif hasattr(future_or_result, "result"):
                    corrupt_files = future_or_result.result()
                else:
                    corrupt_files = future_or_result
            except Exception as exc:
                print(f"Download failed for {acquisition_date}: {exc}")
                retry_requests[acquisition_date] = None
                return
            if corrupt_files:
                retry_requests[acquisition_date] = corrupt_files

        if nproc == 1:
            for acquisition_date in dates:
                record_download_result(
                    acquisition_date,
                    lambda acquisition_date=acquisition_date: download_one(acquisition_date),
                )
        else:
            with ThreadPoolExecutor(max_workers=nproc) as executor:
                futures = {
                    acquisition_date: executor.submit(download_one, acquisition_date)
                    for acquisition_date in dates
                }
                for acquisition_date, future in futures.items():
                    record_download_result(acquisition_date, future)

        final_corrupt_files = []
        if retry_requests:
            print("Retrying failed or corrupt RAW downloads")
            for acquisition_date, corrupt_files in retry_requests.items():
                print(f"waiting 5 seconds before retrying {acquisition_date}")
                time.sleep(5)
                try:
                    remaining_corrupt = download_one(
                        acquisition_date,
                        raw_products_to_download=corrupt_files,
                    )
                except Exception as exc:
                    print(f"Retry failed for {acquisition_date}: {exc}")
                    if corrupt_files:
                        final_corrupt_files.extend(
                            f"{acquisition_date}/{name}" for name in corrupt_files
                        )
                else:
                    if remaining_corrupt is False and corrupt_files:
                        remaining_corrupt = corrupt_files
                    final_corrupt_files.extend(
                        f"{acquisition_date}/{name}" for name in (remaining_corrupt or [])
                    )
        if final_corrupt_files:
            print("RAW zip files still corrupt or unavailable after retry:")
            print_items(final_corrupt_files)
        print('Downloading finished')
    if perform_focusing:
        focus_dates = []
        for acquisition_date in dates:
            required_raw_products = get_required_raw_products(frame, acquisition_date)
            raw_date_dir = frame_dir / "RAW" / acquisition_date
            missing_raw_products = []
            if not required_raw_products:
                print(
                    f"Skipping focusing {acquisition_date}: could not determine "
                    "the RAW products required for this epoch."
                )
                continue
            for product in required_raw_products:
                product_name = Path(str(product).strip()).name
                if not product_name.endswith(".zip"):
                    product_name += ".zip"
                raw_zip = raw_date_dir / product_name
                raw_safe = raw_date_dir / product_name.removesuffix(".zip")
                if not raw_zip.is_file() and not raw_safe.is_dir():
                    missing_raw_products.append(product_name)
            if missing_raw_products:
                print(
                    f"Skipping focusing {acquisition_date}: required RAW files are missing:"
                )
                print_items(missing_raw_products)
                continue
            focus_dates.append(acquisition_date)
        dates = focus_dates

        # --------------------------------------------------
        # Config setup
        # --------------------------------------------------
        extract_zips = True
        if normal_focusing:
            config = os.path.join(os.environ['LiCSARpath'],'misc','gafa_s1_iw_ipf.toml')
            output_suffix = "_normal"
        else:
            config = os.path.join(os.environ['LiCSARpath'],'misc','gafa_s1_iw_fullspectrum.toml')
            output_suffix = "_extended"
        custom_config = {
            # "paths": {
            #    "sentinel1": {
            #        "aux": str(auxpath)
            #    }
            # },
            "geometry": {
                "ref_height": refhei
            }
        }
        if send2slurm:
            submit_focus_jobs_slurm(
                dates,
                frame,
                frame_dir,
                config,
                custom_config,
                extract_zips,
                overwrite,
                output_suffix,
                convert_to_gamma_after_focusing,
            )
            print('Focusing running in SLURM - you should wait to finish before running further steps (see below)')
            print('-- or you can add: sleep 10800 ')
        else:
            if nproc == 1:
                for acquisition_date in dates:
                    focus_date(
                        acquisition_date,
                        frame,
                        frame_dir,
                        config,
                        custom_config,
                        extract_zips,
                        overwrite,
                        output_suffix,
                        convert_to_gamma_after_focusing
                    )
            else:
                with ProcessPoolExecutor(max_workers=nproc) as executor:
                    futures = [
                        executor.submit(
                            focus_date,
                            acquisition_date,
                            frame,
                            frame_dir,
                            config,
                            custom_config,
                            extract_zips,
                            overwrite,
                            output_suffix,
                            convert_to_gamma_after_focusing,
                        )
                        for acquisition_date in dates
                    ]
                    for future in futures:
                        future.result()
            print("Focusing finished. Result is in " + str(frame_dir))
    if perform_focusing:
        print('Procedure for further steps:')
        print('# prepare Copernicus DEM')
        if not subset:
            hgtif = os.path.join(os.environ['LiCSAR_public'], str(int(frame[:3])),frame,'metadata', frame+'.geo.hgt.tif')
            hgt = rasterio.open(hgtif)
            l,b,r,t=hgt.bounds
            print(f'cd {str(frame_dir)}; mkdir DEM; mk_copdem DEM/dem_crop {l-0.2} {r+0.2} {b-0.2} {t+0.2}')
        else:
            l, r, b, t = subset
            print(f'cd {str(frame_dir)}; mkdir DEM; mk_copdem DEM/dem_crop {l - 0.2} {r + 0.2} {b - 0.2} {t + 0.2}')
        # print('for x in `ls SLC`; do convert2Xcomplex.sh SLC/$x SCOMPLEX; done')
        # get m:
        dates.sort()
        m = dates[int(len(dates)/2)]
        # mn = dates[int(len(dates) / 2)+1]
        # print(f'echo {m} > tocoreg') # ; echo {mn} >> tocoreg')
        # print('createSLCtab SLC/$epoch/$epoch slc > tab/$epoch"_tab"')
        # print('multilookSLC $epoch 20 4')
        # print('LiCSAR_02_coreg.py -f '+frame+' -d . -m '+m+' -R -E -k -l tocoreg') # this would regenerate geo folder.. if this exists, use -i
        print('# create local geocoding tables and convert to LiCSAR directory structure (resamples data - long run in terminal - will be improved)')
        print('LiCSAR_02_coreg.py --skipcoreg -f ' + frame + ' -d . -m ' + m)
        print('# create basic set of BOI and SOI extended data - work in progress. Will be sent to LOTUS')
        print('shacs_framegap')
        # print('framebatch_postproc_coreg.sh -R '+frame+' 1')
        # print('echo "framebatch_gapfill.sh -b 1" > framebatch_x_postcoreg_iteration.nowait.sh; chmod 777 framebatch_x_postcoreg_iteration.nowait.sh')
        # this will not work due to cross normal SLC with extended SLC
        # print('licsar_make_frame.sh -n -f '+frame+' 0 0 2013-01-01 2013-01-02; mkdir $BATCH_CACHE_DIR/'+frame+'/log')
        # print('convert2Xcomplex.sh $BATCH_CACHE_DIR/'+frame+'/RSLC/*')
        # print('cd $BATCH_CACHE_DIR; framebatch_postproc_coreg.sh -f '+frame+' 1; rm -r '+frame+'/LUT')


'''
1.gafa_frame_inputs.py
2.gafa_focusing.py
are in:
/gws/ssde/j25a/nceo_geohazards/vol2/LiCS/temp/insar_proc/mnergizci/from_home/softwares/licsar_proc/python/LiCSAR_lib
but libs need:
/gws/ssde/j25a/nceo_geohazards/vol2/LiCS/temp/insar_proc/mnergizci/ESBOI_mynmar/examples/

'''


def _parse_yyyymmdd(value):
    try:
        return dt.datetime.strptime(value, "%Y%m%d").date()
    except ValueError as exc:
        raise argparse.ArgumentTypeError("date must be in YYYYMMDD format") from exc


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Download and/or focus Sentinel-1 RAW epochs for a LiCSAR frame. Results in $BATCH_CACHE_DIR/shacs/$frame."
    )
    parser.add_argument("--frame", required=True,
                        help="LiCSAR frame ID, e.g. 144A_06083_131313 (mandatory)")
    parser.add_argument(
        "--start-date",
        type=_parse_yyyymmdd,
        metavar='YYYYMMDD',
        default=dt.date(2026, 1, 1),
        help="First date to search (YYYYMMDD; default: 20260101)",
    )
    parser.add_argument(
        "--end-date",
        type=_parse_yyyymmdd,
        metavar='YYYYMMDD',
        default=dt.date(2026, 2, 1),
        help="Last date to search (YYYYMMDD; default: 20260201)",
    )
    parser.add_argument("--download", action="store_true", help="Download required RAW products.")
    parser.add_argument("--focus", action="store_true", help="Focus available RAW epochs.")
    parser.add_argument("--normal-focusing", action="store_true", help="Use normal IPF focusing.")
    parser.add_argument("--overwrite", action="store_true", help="Do not skip existing SLC epochs.")
    parser.add_argument(
        "--no-gamma-conversion",
        action="store_true",
        help="Do not convert focused GAFA products to GAMMA format.",
    )
    parser.add_argument(
        "--nproc",
        type=int,
        default=1,
        help="Number of parallel download/focusing workers (default: 1).",
    )
    parser.add_argument(
        "--test-monthlies",
        action="store_true",
        help="Select at most one available epoch per month, near the 15th.",
    )
    parser.add_argument(
        "--send2slurm",
        action="store_true",
        help="Submit focusing as a SLURM job array.",
    )
    parser.add_argument("--subset", nargs=4, type=float,
                        metavar=("MINLON", "MAXLON", "MINLAT", "MAXLAT"),
                        help="work only with frame bursts on subset set as --subset minlon maxlon minlat maxlat")
    args = parser.parse_args(argv)
    if not args.download and not args.focus:
        parser.error("select at least one of --download or --focus")
    if args.nproc < 1:
        parser.error("--nproc must be at least 1")
    if args.end_date < args.start_date:
        parser.error("--end-date must not be earlier than --start-date")
    # check frame:
    if not lq.check_frame(args.frame):
        parser.error("The frame "+args.frame+" does not exist in LiCSInfo database")
    if not args.subset:
        subset = None
    else:
        subset = args.subset
        l, r, b, t = subset
        if t < b or r < l:
            parser.error("The subset is wrong - should be minlon maxlon minlat maxlat")
    process_frame_daterange(
        args.frame,
        startdate=args.start_date,
        enddate=args.end_date,
        normal_focusing=args.normal_focusing,
        overwrite=args.overwrite,
        perform_download=args.download,
        perform_focusing=args.focus,
        convert_to_gamma_after_focusing=not args.no_gamma_conversion,
        nproc=args.nproc,
        test_monthlies=args.test_monthlies,
        send2slurm=args.send2slurm,
        subset = subset
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

'''
to get slcs:
slcs = s1.get_images_for_frame('002A_16128_292828', s1.dt.date(2026,3,6), s1.dt.date(2026,3,7), prodType='SLC', asf = False)
slcs.sort()
raws = s1.get_images_for_frame('002A_16128_292828', s1.dt.date(2026,3,6), s1.dt.date(2026,3,7), prodType='RAW', asf = False)
raws.sort()
a=[]
for s in slcs:
    print(s)
    a.append(identify_raw_covering_slc(s, raws))

a.sort()
for x in a:
    print(x)


to get required PODs:
import orbit_lib as o
o.get_orbit_filenames_for_datetime(pd.Timestamp(2026,3,7,20,55,5, tz='UTC'))

to get required AUXs:
download_s1_aux.py --product S1D_IW_RAW__0SSH_20260307T205606_20260307T205638_001793_0028CF_7196 --platform S1D --dry-run

to get DEM:
mk_copdem_listonly 002A_16128_292828.geo.hgt.tif
'''