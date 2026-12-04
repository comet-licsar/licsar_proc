#!/bin/bash

# 2023 : ML (with great support of Muhammet Nergizci)

if [ -z $1 ]; then 
 echo "USAGE: provide pair, and keep being in the frame folder"
 echo "e.g. create_bovl_ifg.sh 20230115_20230127 [0] [1]... to generate bovl ddiff ifg between those dates."
 echo "Optional param [0] would NOT filter the bovl, and [1] would generate per swath first (TBC.. for coh filter)"
 exit
fi

filterit=1
if [ ! -z $2 ]; then
 if [ $2 == 0 ]; then filterit=0;
 else
  echo "provided unexpected extra parameter, cancelling now"; exit
 fi
fi

perswath=0
if [ ! -z $3 ]; then
 if [ $3 == 1 ]; then perswath=1;
 else
  echo "provided unexpected extra parameter, cancelling now"; exit
 fi
fi

source $LiCSARpath/lib/LiCSAR_bash_lib.sh

m=`echo $1 | cut -d '_' -f1`
s=`echo $1 | cut -d '_' -f2`
pair=$1
master=`get_master`
frame=`pwd`
frame=`basename $frame`
if [ `echo $frame | wc -m` != 18 ]; then echo "not in frame folder"; exit; fi

## first of all, do tabs:
if [ ! -f tab/$m'R_tab' ]; then
createSLCtab_frame RSLC/$m/$m rslc $frame > tab/$m'R_tab'
fi
if [ ! -f tab/$s'R_tab' ]; then
createSLCtab_frame RSLC/$s/$s rslc $frame > tab/$s'R_tab'
fi

mkdir -p IFG/$pair
stab=tab/$s'R_tab'
mtab=tab/$m'R_tab'
mastertab=tab/$master'R_tab'
if [ ! -f $mastertab ]; then
 createSLCtab_frame RSLC/$master/$master rslc $frame > $mastertab
fi

movlfile=IFG/$pair/$m'_overlaps'
sovlfile=IFG/$pair/$s'_overlaps'


if [ $perswath -lt 1 ]; then
  # uglier way, but can be ok for 20 4 multilooking..(not that huge mosaics)
  # PLAN: create ifgs and cc per swath, mask based on cc, merge the (masked) ifgs
  i=0
  while IFS= read -r line; do
      ((i++))
      printf '%s\n' "$line" > "$mtab.$i"
  done < "$mtab"
  i=0
  while IFS= read -r line; do
      ((i++))
      printf '%s\n' "$line" > "$stab.$i"
  done < "$stab"
  i=0
  while IFS= read -r line; do
      ((i++))
      printf '%s\n' "$line" > "$mastertab.$i"
  done < "$mastertab"
  for j in `seq $i`; do
    ScanSAR_burst_overlap $mtab.$j $movlfile.$j 1 1 0 0 $mastertab.$j >/dev/null
    ScanSAR_burst_overlap $stab.$j $sovlfile.$j 1 1 0 0 $mastertab.$j >/dev/null

    create_offset $movlfile.$j.fwd.slc.par $sovlfile.$j.fwd.slc.par IFG/$pair/ovfwd.$j.offset 1 1 1 0 >/dev/null
    create_offset $movlfile.$j.bwd.slc.par $sovlfile.$j.bwd.slc.par IFG/$pair/ovbwd.$j.offset 1 1 1 0 >/dev/null

    #4. Make ifgs of backwards and forwards
    SLC_intf $movlfile.$j.bwd.slc $sovlfile.$j.bwd.slc $movlfile.$j.bwd.slc.par $sovlfile.$j.bwd.slc.par IFG/$pair/ovbwd.$j.offset IFG/$pair/bwd.ifg.$j 1 1 0 - 0 0 >/dev/null
    SLC_intf $movlfile.$j.fwd.slc $sovlfile.$j.fwd.slc $movlfile.$j.fwd.slc.par $sovlfile.$j.fwd.slc.par IFG/$pair/ovfwd.$j.offset IFG/$pair/fwd.ifg.$j 1 1 0 - 0 0 >/dev/null

    # 5. combine them into bovl ifg
    python3 - << EOF
import numpy as np
import os

fwd = "IFG/$pair/fwd.ifg.$j"
bwd = "IFG/$pair/bwd.ifg.$j"
out = "IFG/$pair/ddiff.$j"

n = os.path.getsize(fwd) // 8      # complex64 = 8 bytes

a = np.memmap(fwd, dtype=np.complex64, mode='r', shape=(n,))
b = np.memmap(bwd, dtype=np.complex64, mode='r', shape=(n,))

chunk = 10_000_000

with open(out,'wb') as fo:
    for i in range(0,n,chunk):
        aa = a[i:i+chunk].byteswap()
        bb = b[i:i+chunk].byteswap()
        (aa*np.conj(bb)).byteswap().tofile(fo)

EOF
    echo "now use coh and mask noise"
    width=`get_value RSLC/$master/$master.IW$j.rslc.par range_samples`

    #width=`get_value IFG/$pair/ovbwd.offset interferogram_width`
    #cc_wave IFG/$pair/ddiff RSLC/$m/$m.rslc.mli RSLC/$s/$s.rslc.mli IFG/$pair/ddiff_coh $width  >/dev/null

    echo "and then just mosaic that ifg"
    - create tab using the masked ddiff and then:
    SLC_mosaic_ScanSAR ...
    echo "ok, and then multi_look it and geocode. done afterwards"
    # python3 -c "import numpy as np; a=np.fromfile('"IFG/$pair/"fwd.ifg."$j"', np.complex64).byteswap(); b=np.fromfile('"IFG/$pair/"bwd.ifg."$j"', np.complex64).byteswap(); c = a*np.conj(b);  c.byteswap().tofile('"IFG/$pair/"ddiff."$j"')"
    # need to get MLI per swath as well, of reference
    #iwmli=RSLC/$master/$master.IW$j.mli
    #if [ ! -f $iwmli ]; then multi_look RSLC/$master/$master.IW$j.rslc RSLC/$master/$master.IW$j.rslc.par $iwmli $iwmli.par 20 4 - - >/dev/null; fi
    # clean (these are huge files!)
    rm $movlfile.$j.?wd.slc $sovlfile.$j.?wd.slc $movlfile.$j.?wd.slc.par $sovlfile.$j.?wd.slc.par
  done
  # so now i have (multilooked) ifgs per swath. let's merge, for a test



else  # perform original approach - good for BOAT, not for eBOAT

# 1. extract burst overlaps, output *fwd.slc, fwd.slc.par, bwd.slc, bwd.slc.par
echo "extracting burst overlaps"
ScanSAR_burst_overlap $mtab $movlfile 20 4 0 0 $mastertab >/dev/null
ScanSAR_burst_overlap $stab $sovlfile 20 4 0 0 $mastertab >/dev/null
#3. Create offset, output offset files of bwd and fwd

create_offset $movlfile.fwd.slc.par $sovlfile.fwd.slc.par IFG/$pair/ovfwd.offset 1 20 4 0 >/dev/null
create_offset $movlfile.bwd.slc.par $sovlfile.bwd.slc.par IFG/$pair/ovbwd.offset 1 20 4 0 >/dev/null

#4. Make ifgs of backwards and forwards
echo "creating bwd and fwd ifgs"
SLC_intf $movlfile.bwd.slc $sovlfile.bwd.slc $movlfile.bwd.slc.par $sovlfile.bwd.slc.par IFG/$pair/ovbwd.offset IFG/$pair/bwd.ifg 20 4 0 - 0 0 >/dev/null
SLC_intf $movlfile.fwd.slc $sovlfile.fwd.slc $movlfile.fwd.slc.par $sovlfile.fwd.slc.par IFG/$pair/ovfwd.offset IFG/$pair/fwd.ifg 20 4 0 - 0 0 >/dev/null

# clean (these are huge files!)
rm $movlfile.?wd.slc $sovlfile.?wd.slc $movlfile.?wd.slc.par $sovlfile.?wd.slc.par

#4.1 Make adf filtering to fwd adn bwd ifg
width=`get_value IFG/$pair/ovbwd.offset interferogram_width`
widthgeo=`get_value geo/EQA.dem_par width`

#if [ $filterit == 1 ]; then
# adf IFG/$pair/bwd.ifg IFG/$pair/bwd.adf.ifg IFG/$pair/bwd.adf.cc $width 1 - - - - - -
# adf IFG/$pair/fwd.ifg IFG/$pair/fwd.adf.ifg IFG/$pair/fwd.adf.cc $width 1 - - - - - -
 # to clean - not needed
# rm IFG/$pair/?wd.adf.cc
#fi
#5. Make their double difference

python3 -c "import numpy as np; a=np.fromfile('"IFG/$pair/"fwd.ifg', np.complex64).byteswap(); b=np.fromfile('"IFG/$pair/"bwd.ifg', np.complex64).byteswap(); c = a*np.conj(b);  c.byteswap().tofile('"IFG/$pair/"ddiff')"
# now, ddiff is after adf (!)
#python3 -c "import numpy as np; a=np.fromfile('"IFG/$pair/"fwd.adf.ifg', np.complex64).byteswap(); b=np.fromfile('"IFG/$pair/"bwd.adf.ifg', np.complex64).byteswap(); c = a*np.conj(b);  c.byteswap().tofile('"IFG/$pair/"ddiff')"


if [ $filterit == 1 ]; then
 echo "filtering"
 #5.2 Make adf double difference 
 #adf IFG/$pair/ddiff.adf IFG/$pair/ddiff.adf.adf IFG/$pair/ddiff.adf.adf.cc $width 1 - - - - - -
 adf IFG/$pair/ddiff IFG/$pair/ddiff.adf IFG/$pair/ddiff_coh_adf $width 1 - - - - - -  >/dev/null
fi
 #6. To create coherence
 # width=3447 
cc_wave IFG/$pair/ddiff RSLC/$m/$m.rslc.mli RSLC/$s/$s.rslc.mli IFG/$pair/ddiff_coh $width  >/dev/null

fi



#7. create geotiffs
#width=`get_value RSLC/$master/$master.rslc.mli.par range_samples`
#width=`get_value IFG/$pair/ovbwd.offset interferogram_width`
#widthgeo=`get_value geo/EQA.dem_par width`

#
if [ $filterit == 1 ]; then
 cpx_to_real IFG/$pair/ddiff.adf IFG/$pair/ddiff_pha_adf $width 4  >/dev/null
fi
cpx_to_real IFG/$pair/ddiff IFG/$pair/ddiff_pha $width 4  >/dev/null

mkdir -p GEOC/$pair
echo "geocoding"
if [ $filterit == 1 ]; then
 geocode_back IFG/$pair/ddiff_coh_adf $width geo/$master.lt_fine GEOC/$pair/ddiff_coh_adf.geo $widthgeo - 0 0  >/dev/null
 geocode_back IFG/$pair/ddiff_pha_adf $width geo/$master.lt_fine GEOC/$pair/ddiff_pha_adf.geo $widthgeo - 0 0  >/dev/null
fi
geocode_back IFG/$pair/ddiff_coh $width geo/$master.lt_fine GEOC/$pair/ddiff_coh.geo $widthgeo - 0 0  >/dev/null
geocode_back IFG/$pair/ddiff_pha $width geo/$master.lt_fine GEOC/$pair/ddiff_pha.geo $widthgeo - 0 0  >/dev/null
#geocode_back IFG/$pair/ddiff_pha.adf $width geo/$master.lt_fine IFG/$pair/ddiff_pha.adf.geo $widthgeo - 0 0
if [ $filterit == 1 ]; then
 data2geotiff geo/EQA.dem_par GEOC/$pair/ddiff_coh_adf.geo 2 GEOC/$pair/$pair.geo.bovldiff.adf.cc.tif 0.0  >/dev/null
 data2geotiff geo/EQA.dem_par GEOC/$pair/ddiff_pha_adf.geo 2 GEOC/$pair/$pair.geo.bovldiff.adf.tif 0.0  >/dev/null
fi
data2geotiff geo/EQA.dem_par GEOC/$pair/ddiff_coh.geo 2 GEOC/$pair/$pair.geo.bovldiff.cc.tif 0.0  >/dev/null
data2geotiff geo/EQA.dem_par GEOC/$pair/ddiff_pha.geo 2 GEOC/$pair/$pair.geo.bovldiff.tif 0.0  >/dev/null
#data2geotiff geo/EQA.dem_par IFG/$pair/ddiff_pha.adf.geo 2 GEOC/$pair/$pair.geo.bovldiff.tif 0.0

## cc
#geocode_back IFG/$pair/ddiff.adf.cc $width geo/$master.lt_fine IFG/$pair/ddiff.adf.cc.geo $widthgeo - 0 0
#data2geotiff geo/EQA.dem_par IFG/$pair/ddiff.adf.cc.geo 2 GEOC/$pair/$pair.bovldiff.adf.cc.geo.tif 0.0


#8. create preview
if [ $filterit == 1 ]; then
 create_preview_wrapped GEOC/$pair/$pair.geo.bovldiff.adf.tif
else
 create_preview_wrapped GEOC/$pair/$pair.geo.bovldiff.tif
fi

#9. transform to mm
bovls_rad2mm.py $frame $pair

# 10. compress the final outputs
if [ $filterit == 1 ]; then tadf='adf.'; else tadf=''; fi
if [ -f GEOC/$pair/$pair.geo.bovldiff.$tadf'tif' ]; then
 mv GEOC/$pair/$pair.geo.bovldiff.$tadf'tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'temp.tif';
 gdal_translate -co COMPRESS=DEFLATE -co PREDICTOR=3 -of GTiff -a_srs EPSG:4326 GEOC/$pair/$pair.geo.bovldiff.$tadf'temp.tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'tif'
 rm GEOC/$pair/$pair.geo.bovldiff.$tadf'temp.tif'
fi
if [ -f GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.tif' ]; then
 mv GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.temp.tif';
 gdal_translate -ot Byte -scale 0 1 0 255 -co COMPRESS=DEFLATE -co PREDICTOR=2 -of GTiff -a_srs EPSG:4326 GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.temp.tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.tif'
 rm GEOC/$pair/$pair.geo.bovldiff.$tadf'cc.temp.tif'
fi
#20181029_20190103.geo.bovldiff.adf.mm.tif
if [ -f GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.tif' ]; then
 mv GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.temp.tif';
 gdal_translate -co COMPRESS=DEFLATE -co PREDICTOR=3 -of GTiff -a_srs EPSG:4326 GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.temp.tif' GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.tif'
 rm GEOC/$pair/$pair.geo.bovldiff.$tadf'mm.temp.tif'
fi

# clean:
rm GEOC/$pair/ddiff* 2>/dev/null
echo "done - check preview of:"
ls GEOC/$pair/$pair.*bovldiff*.png
chmod 777 GEOC/$pair/*
