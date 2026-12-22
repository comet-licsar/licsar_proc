#!/bin/bash
###################################
# run this script to prepare dataset for STAMPS PS processing
# 
# Dependencies: GMT and GAMMA software
#
# Author: Milan Lazecky
###################################

if [ -z "$1" ]; then
cat << __EOFHD

  based on Pablo Gonzalez code from 2015-11-12, but after major modification - this script allows exporting frame data for PS processing in stamps
    just run with any one parameter.
  
  testing version. we assume you are in standard LiCSAR processing directory, i.e. with geo and RSLC folders.

  Optional arguments:
  -m YYYYMMDD : to set custom reference epoch (otherwise the middle epoch is used)
  -s YYYYMMDD : to set startdate
  -e YYYYMMDD : to set enddate
  -G lon1/lon2/lat1/lat2 : clip to this AOI

__EOFHD
  exit 1
fi
#maxdate=20180501

# source $LiCSARpath/lib/LiCSAR_bash_lib.sh
#master=`get_master`
startdate=19840126
enddate=21000101
gacos=0
clip=0

while getopts ":s:e:gG:m:" option; do
 case "${option}" in
  s) startdate=${OPTARG};
     ;;
  e) enddate=${OPTARG};
     ;;
  m) master=${OPTARG};
     if [ ! -d RSLC/$master ]; then echo "no such RSLC: "$master; exit; fi
     echo "setting reference epoch to "$master
     ;;
  g) gacos=1;
     echo "correcting atmo using GACOS data";
     ;;
  G) aoi=${OPTARG};
     clip=1;
     ;;
 esac
done
shift $((OPTIND -1))

if [ $gacos -gt 0 ]; then
  if [ ! -d GACOS ]; then
    echo "No GACOS directory - make sure it exists and that it contains files in the expected form of e.g. 20240420.sltd.geo.tif "
    exit
  fi
fi

if [ $clip == 1 ]; then
  i=1
  while [ -d subclip.$i ]; do
    let i=$i+1
  done
  outfld=subclip.$i
  echo "clipping to "$outfld
  clip_slc.sh $outfld `echo $aoi | sed 's/\// /g'` 0 0.00027 0 0
  cd $outfld
  if [ $gacos -gt 0 ]; then
    ln -s ../GACOS
  fi
fi

if [ -z $master ]; then
  rm tom.txt 2>/dev/null
  echo "picking up central (modus) epoch as primary - only basic check for rslc consistence"
  for x in `ls RSLC | grep ^[1-2]*`; do
    if [ -f RSLC/$x/$x.rslc ]; then
      if [ `ls RSLC/$x/$x.rslc -al | gawk {'print $5'}` == 0 ]; then echo $x".rslc is empty file"; else
        if [ $x -ge $startdate ] && [ $x -le $enddate ]; then echo $x >> tom.txt; fi
      fi
    fi
  done
  let mo=`cat tom.txt | wc -l`/2
  master=`sed -n "${mo}p" tom.txt`
  echo "selected "$master" for primary epoch"
fi
master_date=$master

# start by making new lt - and skip the 'fine' now

#dem_par_file=geo/EQA.dem_par        # e.g., geo/EQA.dem_par
#input_lookuptable=geo/$master.lt_fine   # e.g., geo/$masterdate.lt_fine


#if [ ! -f geo/EQA.dem_par ]; then

echo "WARNING - we have to create new geocoding tables, but at this moment, we loose the fine coregistration so expect geocoding errors (you may fix manually)"
 echo 'preparing data for geocoding'
if [ ! -f DEM/dem_crop.dem ]; then
  if [ ! -f geo/EQA.dem_par ]; then
    echo "please include either DEM or geo directory here"
    exit
  else
    echo "using geo/EQA.dem"
    gc_map RSLC/$master/$master.rslc.par - geo/EQA.dem_par geo/EQA.dem tostamps.demseg.par tostamps.demseg tostamps.lt - - - - - tostamps.inc - - - 0 1 >/dev/null
  fi
else
 gc_map RSLC/$master/$master.rslc.par - DEM/dem_crop.dem_par DEM/dem_crop.dem tostamps.demseg.par tostamps.demseg tostamps.lt - - - - - tostamps.inc - - - 0 1 >/dev/null
fi
 dem_par_file=tostamps.demseg.par
 input_lookuptable=tostamps.lt
 demseg=tostamps.demseg
#else
#  echo "using existing geocoding tables"
#  demseg=geo/EQA.dem
#  dem_par_file=geo/EQA.dem_par
#  input_lookuptable=`ls geo/????????.lt_fine | head -n1`
#fi

width=`grep range_samples RSLC/$master/$master.rslc.par | gawk {'print $2'}`
length=`grep azimuth_lines RSLC/$master/$master.rslc.par | gawk {'print $2'}`
rangeres=`grep range_pixel_spacing RSLC/$master/$master.rslc.par | gawk {'print $2'}`


# Extract geocoding information to generate the lon and lat matrices
lat=`awk '$1 == "corner_lat:" {print $2}' ${dem_par_file}`
lon=`awk '$1 == "corner_lon:" {print $2}' ${dem_par_file}`
latstep=`awk '$1 == "post_lat:" {print $2}' ${dem_par_file}`
lonstep=`awk '$1 == "post_lon:" {print $2}' ${dem_par_file}`
length_dem=`awk '$1 == "nlines:" {print $2}' ${dem_par_file}`
width_dem=`awk '$1 == "width:" {print $2}' ${dem_par_file}`
lat1=`echo $lat $latstep $length_dem | awk '{printf "%7f", ($1+($2*($3-1)));}'` # Substract one because width starts at zero
lon1=`echo $lon $lonstep $width_dem | awk '{printf "%7f", ($1+($2*($3-1)));}'`
latstep=`awk '$1 == "post_lat:" {if($2<0) printf "%7f", -1*$2; else printf "%7f", $2}' ${dem_par_file}`
lonstep=`awk '$1 == "post_lon:" {if($2<0) printf "%7f", -1*$2; else printf "%7f", $2}' ${dem_par_file}`

# From geocoded coordinates to radar coordinates
# Longitude file
gmt grdmath -R${lon}/${lon1}/${lat1}/${lat} -I${width_dem}+/${length_dem}+ X = geo.grd	#make the lon grid
#gmt grdmath -R${lon}/${lon1}/${lat1}/${lat} -I${width}+/${length}+ X = geo.grd	#make the lon grid
gmt grd2xyz geo.grd -ZTLf > geo.raw # take lons
swap_bytes geo.raw geolon.raw 4 >/dev/null # set lons to 4-byte floats
#rashgt geolon.raw - $width_dem - - - 5 5 0.05 - - - lon_dem.ras # To check results
echo "geocode ${input_lookuptable} geolon.raw ${width_dem} geo/${master_date}.lon ${width} ${length} 0 0 "
geocode ${input_lookuptable} geolon.raw ${width_dem} geo/${master_date}.lon ${width} ${length} 0 0 >/dev/null


#swap_bytes geo/${master_date}.lon geo/${master_date}.lon.raw 4 >/dev/null
#rashgt tmp.raw - $width - - - 5 5 0.05 - - - lon.ras # To check results

# Latitude file
gmt grdmath -R${lon}/${lon1}/${lat1}/${lat} -I${width_dem}+/${length_dem}+ Y = geo.grd  
gmt grd2xyz geo.grd -ZTLf > geo.raw
swap_bytes geo.raw geolat.raw 4 >/dev/null 
#rashgt geolat.raw - $width_dem - - - 5 5 0.05 - - - lat_dem.ras # To check results
echo "geocode ${input_lookuptable} geolat.raw ${width_dem} geo/${master_date}.lat ${width} ${length} 0 0 "
geocode ${input_lookuptable} geolat.raw ${width_dem} geo/${master_date}.lat ${width} ${length} 0 0 >/dev/null 
#swap_bytes geo/${master_date}.lat geo/${master_date}.lat.raw 4 >/dev/null 
#rashgt tmp.raw - $width - - - 5 5 0.05 - - - lat.ras # To check results



# let us prepare everything in little endian (also, use adapted mt_prep_gamma - see /nfs/a1/software/StaMPS_v4.1b_ML/bin/mt_prep_gamma in hal)

mkdir -p INSAR_$master/geo
mkdir INSAR_$master/rslc INSAR_$master/diff0
swap_bytes geo/${master_date}.lat INSAR_$master/geo/$master.lat 4 >/dev/null
swap_bytes geo/${master_date}.lon INSAR_$master/geo/$master.lon 4 >/dev/null



cat << EOF >fix_lonlat.py
# print('If you run this from INSAR* folder, please avoid byteswapping below!')
width=$width
length=$length
lonfile='INSAR_$master/geo/$master.lon'
latfile='INSAR_$master/geo/$master.lat'

import numpy as np
import matplotlib.pyplot as plt
import xarray as xr

lon=np.fromfile(lonfile, dtype=np.float32) #.byteswap()
lat=np.fromfile(latfile, dtype=np.float32) #.byteswap()

lon=lon.reshape((length,width))
lat=lat.reshape((length,width))
lon[lon==0] = np.nan
lat[lat==0] = np.nan

lonxr=xr.DataArray(lon)
#lonxr.plot(); plt.show()
lonxr=lonxr.interpolate_na('dim_0','linear')
lonxr=lonxr.interpolate_na('dim_1','linear')
lonxr=lonxr.interpolate_na('dim_0','nearest')
lonxr=lonxr.interpolate_na('dim_1','nearest')

latxr=xr.DataArray(lat)
latxr=latxr.interpolate_na('dim_0','linear')
latxr=latxr.interpolate_na('dim_1','linear')
latxr=latxr.interpolate_na('dim_0','nearest') # just in case..
latxr=latxr.interpolate_na('dim_1','nearest')

#lat=latxr.fillna(0).values
#lon=lonxr.fillna(0).values  # not good idea..

latxr.values.tofile(latfile)
lonxr.values.tofile(lonfile)

exit()
EOF

# ok, let's just run this..
echo "updating lon/lat files"
python3 fix_lonlat.py # checkthis_correct_lonlat_as_it_might_be_needed.py
rm fix_lonlat.py

# make 1-1 hgt
hgt=geo/${master}_dem.rdc
geocode ${input_lookuptable} $demseg ${width_dem} $hgt ${width} ${length} 1 0 >/dev/null
swap_bytes $hgt INSAR_$master/geo/${master}_dem.rdc 4 >/dev/null


#cp geo/${master}.hgt INSAR_$master/geo/${master}_dem.rdc
#cp geo/${master}.diff_par INSAR_$master/geo/${master}.diff_par


echo "selecting dataset"
rm slist.txt 2>/dev/null
msize=`ls -al RSLC/$master/$master.rslc | gawk {'print $5'}`
if [ -z $enddate ]; then enddate=999999999; fi
if [ -z $startdate ]; then startdate=0; fi
for x in `ls RSLC`; do 
 if [ $x != $master ] && [ $x -le $enddate ] && [ $x -ge $startdate ] && [ -f RSLC/$x/$x.rslc ]; then
  ssize=`ls -al RSLC/$x/$x.rslc | gawk {'print $5'}`
  if [ $msize -eq $ssize ]; then
   echo $x >> slist.txt
  fi
 fi
done



# Now prepare the gacos, eventually
if [ $gacos -gt 0 ]; then
 echo "preparing GACOS corrections"
 cat << EOF >gacos_fillgaps.py
#!/usr/bin/env python
import sys
disfile=sys.argv[1]

width=$width
length=$length

import numpy as np
# import matplotlib.pyplot as plt
import xarray as xr

dis=np.fromfile(disfile, dtype=np.float32)

dis=dis.reshape((length,width))
dis[dis==0] = np.nan

disxr=xr.DataArray(dis)
disxr=disxr.interpolate_na('dim_0','linear')
disxr=disxr.interpolate_na('dim_1','linear')
disxr=disxr.interpolate_na('dim_0','nearest')
disxr=disxr.interpolate_na('dim_1','nearest')
disxr=disxr.fillna(float(disxr.median()))

del dis
disxr.values.tofile(disfile)

exit()
EOF
 chmod 777 gacos_fillgaps.py
 gacosrdir=INSAR_$master/GACOS_RD
 mkdir -p $gacosrdir
 cp slist.txt slist.g.txt
 echo $master >> slist.g.txt
 for ep in `cat slist.g.txt`; do
   echo $ep
   gdalwarp2match.py GACOS/$ep.sltd.geo.tif geo.grd $gacosrdir/$ep.geo.tif >/dev/null 2>/dev/null
   gmt grdconvert $gacosrdir/$ep.geo.tif $gacosrdir/$ep.geo.grd
   gmt grd2xyz $gacosrdir/$ep.geo.grd -ZTLf > $gacosrdir/$ep.geo.raw
   swap_bytes $gacosrdir/$ep.geo.raw $gacosrdir/$ep.geo.BE.raw 4 >/dev/null
   geocode ${input_lookuptable} $gacosrdir/$ep.geo.BE.raw ${width_dem} $gacosrdir/$ep.BE.raw ${width} ${length} 0 0 >/dev/null
   swap_bytes $gacosrdir/$ep.BE.raw $gacosrdir/$ep.le.raw 4  >/dev/null
   ./gacos_fillgaps.py $gacosrdir/$ep.le.raw
   swap_bytes $gacosrdir/$ep.le.raw $gacosrdir/$ep.BE.raw 4  >/dev/null
   # subtract the phase from RSLC using:  // does not work, maybe due to S1 ramp? will do this at the ifg stage
   # create_diff_par RSLC/$ep/$ep.rslc.par - RSLC/$ep/$ep'_diffpar' 1 0 >/dev/null
   # sub_phase RSLC/$ep/$ep.rslc $gacosrdir/$ep.BE.raw RSLC/$ep/$ep'_diffpar' RSLC/$ep/$ep.rslc.gacosed 2 0 0 >/dev/null
   # but this seems not doing best job (at all!) tried le or diffpar for ifg. not working.
 done
fi
###

#master=`ls geo/*rdc | cut -d '/' -f2 | cut -d '_' -f1`
#msize=`ls -al rslc/$master.rslc | gawk {'print $5'}` 
#for xx in `ls rslc/*.rslc`; do
# x=`basename $xx | cut -d '.' -f1`
# ssize=`ls -al rslc/$x.rslc | gawk {'print $5'}` 
# if [ ! $msize -eq $ssize ]; then
#   echo $x
#   rm rslc/$x.rsl* diff0/*$x*
# fi
#done
###

echo "generating/copying ifgs and their baselines, byteswapping rslcs"
mkdir -p stampsifgtemp
for x in `cat slist.txt`; do
 pair=$master'_'$x
 echo 'generating '$pair
 ifg=stampsifgtemp/$pair.diff
 #create_diff_par RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par $ifg'_diffpar'
 create_offset RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par $pair.off 1 1 1 0 >/dev/null # for PS - keep no multilooking
 phase_sim_orb RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par $pair.off $hgt $pair.simorb >/dev/null
 #SLC_diff_intf RSLC/$master/$master.rslc RSLC/$x/$x.rslc RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par $pair.off $pair.simorb $ifg 1 1 0 0 >/dev/null
 #SLC_intf2 RSLC/$master/$master.rslc RSLC/$x/$x.rslc RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par - - - - $ifg stampsifgtemp/$pair.cc 1 1 - - - - $pair.simorb
 SLC_intf2 RSLC/$master/$master.rslc RSLC/$x/$x.rslc RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par - - - - $ifg stampsifgtemp/$pair.cc 1 1 - - - - $pair.simorb >/dev/null
 if [ $gacos -gt 0 ]; then
    # now create the gacos aps ---- empirically checked... the sign is 100% correct now
    python3 -c "
m='$gacosrdir/$master.le.raw'
s='$gacosrdir/$x.le.raw'
width=$width
length=$length
import numpy as np
m=np.fromfile(m, dtype=np.float32)
s=np.fromfile(s, dtype=np.float32)
delay=m-s
delay=delay - np.mean(delay)
delay.byteswap().tofile('stampsifgtemp/$pair.aps')
    "
    create_diff_par RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par stampsifgtemp/$x'_diffpar' 1 0 >/dev/null
    # create_diff_par RSLC/${mdate}/${mdate}.rslc.mli.par RSLC/${sdate}/${sdate}.rslc.mli.par IFG/${mdate}_${sdate}/${mdate}_${sdate}.diff_par 1 0
    mv $ifg $ifg.orig
    sub_phase $ifg.orig stampsifgtemp/$pair.aps stampsifgtemp/$x'_diffpar' $ifg 1 0 0  >/dev/null
     # geocode_back stampsifgtemp/20241003_20241015.diff $width $input_lookuptable GEOC/$pair/$pair.geo.diff $width_dem $length_dem - -
     # data2geotiff $dem_par_file GEOC/$pair/$pair.geo.diff 2 GEOC/$pair/$pair.geo.diff.tif 0.0
 fi
 #cc_wave $ifg
 base_init RSLC/$master/$master.rslc.par RSLC/$x/$x.rslc.par $pair.off $ifg INSAR_$master/diff0/$pair.base 0 >/dev/null
 if [ `ls -al INSAR_$master/diff0/$pair.base | gawk {'print $5'}` -eq 0 ]; then
  echo "some error with epoch "$x" - skipping"
 else
  # swapping to little endian: ifgs are FCOMPLEX, rslcs are SCOMPLEX, ccs are FLOAT
  swap_bytes $ifg INSAR_$master/diff0/$pair.diff 4 >/dev/null
  swap_bytes stampsifgtemp/$pair.cc INSAR_$master/diff0/$pair.cc 4 >/dev/null
  cp RSLC/$x/$x.rslc.par INSAR_$master/rslc/.
  swap_bytes RSLC/$x/$x.rslc INSAR_$master/rslc/$x.rslc 2 >/dev/null
 fi
 rm $pair.off $pair.simorb
done
# adding also the reference epoch:
cp RSLC/$master/$master.rslc.par INSAR_$master/rslc/.
swap_bytes RSLC/$master/$master.rslc INSAR_$master/rslc/$master.rslc 2 >/dev/null

# cleaning
rm -rf stampsifgtemp



# adding more info
echo 1 > INSAR_$master/slc_osfactor.1.in
echo 0.05546576 > INSAR_$master/lambda.1.in
#echo 2.3295 > rangepixelsize.1.in
echo $rangeres > INSAR_$master/rangepixelsize.1.in

# Cleaning
#rm -f geo.raw geolon.raw geolat.raw geo.grd

pxperpatchsq=500
#width=`cat width.txt`
#master=`ls geo/*lat | cut -d '/' -f2 | cut -d '.' -f1`

let RP=$width/$pxperpatchsq
let AP=$length/$pxperpatchsq
RP=5
AP=1
cat << EOF > INSAR_$master/stamps_proc.sh
source /nfs/a1/software/StaMPS_v4.1b_ML/StaMPS_CONFIG.bash
module load matlab

# mt_prep_gamma $master \`pwd\` 0.4 $RP $AP 100 50 >/dev/null

ls rslc/*.rslc > calamp.in
calamp calamp.in $width calamp.out s 0

# extra check (it helps)
for epoch in \`grep ".rslc 0" calamp.out | gawk {'print \$1'} | rev | cut -d '.' -f2 | cut -d '/' -f1 | rev\`; do
 echo "removing empty "\$epoch
 rm diff0/*$epoch.* rslc/$epoch.*
done

mt_prep_gamma $master \`pwd\` 0.4 $RP $AP 100 50

# matlab -nodesktop -nosplash -r "addpath('/nfs/a1/software/StaMPS_v4.1b_ML/matlab'); addpath('/nfs/a1/software/StaMPS_bjmarfito/matlab'); \
# setparm('ref_radius',300);setparm('ref_centre_lonlat',[18.55752423, 49.84894293]); \

# TODO: should add setparm('scn_deramp_ifg',[all ifgs]); somehow..

matlab -nodesktop -nosplash -r "addpath('/nfs/a1/software/StaMPS_v4.1b_ML/matlab'); \
getparm; setparm('max_topo_err',20); setparm('gamma_change_convergence',0.01); setparm('gamma_max_iterations',3); \
setparm('weed_time_win',365); setparm('weed_standard_dev',1.3); \
setparm('clap_win',32); \
setparm('merge_resample_size',0); setparm('small_baseline_flag','n');  \
setparm('unwrap_time',365); setparm('unwrap_gold_alpha',0.8); setparm('unwrap_gold_n_win',16); setparm('unwrap_grid',400); \
stamps(1,6); setparm('unwrap_spatial_cost_func_flag','n'); setparm('subtr_tropo','n'); setparm('scla_deramp','y'); stamps(7,7); \
ps_calc_ifg_std;a=load('ifgstd2.mat');setparm('scla_drop_i',find(a.ifg_std>50)'); \
stamps(6,6); setparm('unwrap_spatial_cost_func_flag','y'); stamps(7,7); \
setparm('unwrap_spatial_cost_func_flag','n'); stamps(6,7); \
a=load('ifgstd2.mat');setparm('scla_drop_i',find(a.ifg_std>55)'); setparm('unwrap_hold_good_values','y'); \
for u=1:2, u, stamps(6,7); end; \
stamps(6,6); ps_plot('v-do',-1); \
it4s1_stamps2csv; \
setparm('scn_time_win',180); setparm('scn_wavelength',500); \
stamps(8,8); ps_plot('v-ds',-1); \
exit"
EOF

chmod 755 INSAR_$master/stamps_proc.sh
echo "now copy the whole INSAR_ folder to Leeds Uni server and run:"
ls INSAR_$master/stamps_proc.sh

if [ $USER == 'earmla' ]; then
  echo "setting for AIRE - you can run airetask.sh for sbatch"
  sed -i 's/\/nfs\/a1\/software/\/users\/earmla\/sw/g' INSAR_$master/stamps_proc.sh
cat << EOF > INSAR_$master/airetask.sh
#!/bin/bash
#SBATCH --job-name=stamps_job_$master
#SBATCH --output=output_%j.out
#SBATCH --error=error_%j.err
#SBATCH --time=1-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G                     # Request 32GB of memory

module load miniforge
module load matlab
conda activate lics

./stamps_proc.sh
EOF
chmod 755 INSAR_$master/airetask.sh
fi
