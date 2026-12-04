################################################################################
#Import Modules
################################################################################
import getopt
import os
import shutil
import re
import datetime
import sys
import numpy as np
import datetime as dt
import subprocess as subp
from LiCSAR_lib.LiCSAR_misc import *

from glob import glob

#Import Gamma functions
from gamma_functions import *
#And import the global configuration
import global_config as gc

################################################################################
#Link master rslc function
################################################################################
def link_master_rslc(masterslcdir, rslcdir, masterdate, lq, job_id):
    """ Creates RSLC dir and links master SLC images
    """
############################################################Create directories
    if not os.path.exists(rslcdir):
        os.mkdir(rslcdir)
    masterrslcdir = os.path.join(rslcdir,masterdate.strftime('%Y%m%d'))
    if os.path.exists(masterrslcdir):
        shutil.rmtree(masterrslcdir)
    os.mkdir(masterrslcdir)
############################################################ Iterate through 
                                                        #and syslink master slcs
    filelist = [x for x in os.listdir(masterslcdir) if '{0}.'.format(
                                    masterdate.strftime('%Y%m%d')) in x]
    filelistnew = [x.replace('.slc','.rslc') for x in filelist]
    try:
        for f1,f2 in zip(filelist,filelistnew):
            os.symlink(os.path.join(masterslcdir,f1),
                       os.path.join(masterrslcdir,f2))
    except:
        print('Something went wrong linking the master SLCs to the '\
                                                    'RSLC directory.')
        return 1
############################################################ Update the job database
    # Populate the RSLC table with the location of the master RSLC
    if job_id != -1:
        print('Attempting to input new rslc MASTER product')
        lq.set_new_rslc_product(job_id, masterdate.strftime('%Y%m%d'),
                -1, masterdate.strftime('%Y%m%d')+'.rslc', masterrslcdir)
    return 0

################################################################################
#geocode dem function
################################################################################
def geocode_dem(masterslcdir,geodir,demdir,procdir,masterdate,outres):
    """ Geocodes the DEM to the master image geometry
    """
############################################################ Create radar coded DEM
    print("\nCreating radar coded DEM:")
    try:
        masterstr = masterdate.strftime('%Y%m%d')
    except:
        masterstr = masterdate
    logfilename = os.path.join(procdir,'log','gc_map_{0}.log'.format(masterstr))
    #create mli parameter file path, dem file path, dem parameter path
    mlipar = os.path.join(masterslcdir,masterstr+'.slc.mli.par')
    if not os.path.exists(mlipar):
        mlipar = os.path.join(masterslcdir,masterstr+'.rslc.mli.par')
    dem = os.path.join(demdir,'dem_crop.dem')
    dempar = os.path.join(demdir, 'dem_crop.dem_par')
    # Get dem res N and E (which are latitude and longitude resolutions?)
    with open(dempar, 'r') as f:
        for line in f:
            if 'post_lat' in line:
                demresN = float(line.split()[1])
            if 'post_lon' in line:
                demresE = float(line.split()[1])
    #calculate oversampling factors for lon/lat
    ovrfactN = str(-1.0*(demresN/outres))
    ovrfactE = str((demresE/outres))
    #create a dem segment file path? map segment?
    demseg = os.path.join(geodir,'EQA.dem')
    #look up table path?
    lut = os.path.join(geodir,masterstr+'.lt')
    #simulated SAR backscatter image
    simsar = os.path.join(geodir,masterstr+'.sim_sar')
    #zenith angle of surface normal vector n 
    u = os.path.join(geodir,'u')
    #orientation angle of n 
    v = os.path.join(geodir,'v')
    #local incidence angle
    inc = os.path.join(geodir,'inc')
    #projection angle
    psi = os.path.join(geodir,'psi')
    #pixel area normalization factor
    pix = os.path.join(geodir,'pix')
    #layover and shadow map
    lsmap = os.path.join(geodir,'ls_map')
############################################################ Calculate look up table
    print("Calculating look-up table...")
    #create a geocoded lookup table. Does this estimate demseg par?
    if not gc_map(mlipar,'-',dem,demseg,lut,ovrfactN,ovrfactE,simsar,
                                      u,v,inc,psi,pix,lsmap,'8','2','',
                                      logfilename):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the DEM lookup table creation.", file=sys.stderr)
        return 1 
############################################################ Simulate DEM amplitude
    #sigma 0 normalization area
    pixsigma = os.path.join(geodir,'pix_sigma0')
    #gamma 0 normalization area
    pixgamma = os.path.join(geodir,'pix_gamma0')
    logfilename = os.path.join(procdir,'log','pixel_area_{0}.log'.format(masterstr))
    print('Simulating DEM amplitude...')
    if not pixel_area(mlipar,demseg,lut,lsmap,inc,pixsigma,pixgamma,logfilename):
        # Error in amplitude simulation
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the DEM amplitude simulation.", file=sys.stderr)
        return 2
############################################################ Create a Diff param file
#    masterstr = masterdate.strftime('%Y%m%d')
    #the pixsigma file from the previous step
    mli1 = os.path.join(geodir,'pix_sigma0')
    mli2 = mlipar[:-4] #The original master mli
    #Diff param file path
    diffpar = os.path.join(geodir,masterstr+'.diff_par')
    logfile = os.path.join(procdir,'log',
                           'create_diff_par_{0}.log'.format(masterstr))
    if not create_diff_par(mli2+'.par','-',diffpar,'1','0',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the DIFF parameter file creation", file=sys.stderr)
        return 3
############################################################ Estimate cross correlation
                                                #offsets between sim and master original
    print('Estimating offsets...')
    #offset file
    offfile = os.path.join(geodir,masterstr+'.offs')
    #redundent variable?
    cofffile = os.path.join(geodir,'coffs')
    #patch cross-correlation
    ccpfile = os.path.join(geodir,masterstr+'.ccp')
    #text file containing offsets
    offsets = os.path.join(geodir,'offsets')
    logfile = os.path.join(procdir,'log',
                           'offset_pwrm_{0}.log'.format(masterstr))
    if not offset_pwrm(mli1,mli2,diffpar,offfile,ccpfile,'256','256',
                       offsets,'2','64','64','0.2',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the cross correlation"\
                                                            "offset estimation.", file=sys.stderr)
        return 3
############################################################ Fit offset function
    coffs = os.path.join(geodir,'coffs')
    logfile = os.path.join(procdir,'log',
                           'offset_fitm_{0}.log'.format(masterstr))
    print('Fitting offsets...')
    if not offset_fitm(offfile,ccpfile,diffpar,coffs,coffs+'ets','0.2','1',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the offset function fittin.", file=sys.stderr)
        return 3 
############################################################ Refine lookup table
    demwidth,demlength = get_dem_size(os.path.join(geodir,'EQA.dem_par')) # isn't this demseg?
    lutfine = os.path.join(geodir,masterstr+'.lt_fine')
    logfile = os.path.join(procdir,'log',
                           'gc_map_fine_{0}.log'.format(masterstr))
    if not gc_map_fine(lut,demwidth,diffpar,lutfine,'1',logfile):
        # Error in lookup table refining
        print("\nError:", file=sys.stderr)
        print("Something went wrong refining the lookup table.", file=sys.stderr)
        return 4
############################################################ create dem seg mli
                                                #by gecoding master mli to demseg
    width, length = get_mli_size(mli2+'.par')
    demsegmli = os.path.join(geodir,'EQA.{0}.slc.mli'.format(masterstr))
    logfile = os.path.join(procdir,'log',
                           'geocode_back_{0}.log'.format(masterstr))
    print('Geocoding...')
    if not geocode_back(mli2,width,lutfine,demsegmli,demwidth,
                                        demlength,'2','0',logfile):
        # Error in lookup table refining
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the DEM mli.", file=sys.stderr)
        return 5
############################################################ Create a height and 
                                    #intensisty ras of the mli2 data based on DEM
    logfile = os.path.join(procdir,'log',
                           'rashgt_{0}_hgt.log'.format(masterstr))
    if int(width)/1000 > 1:
        reducfac = str(int(width)/1000)
    else:
        reducfac = '1'
    if not rashgt(demseg,demsegmli,str(demwidth),'-','-','-',reducfac,reducfac,'500',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the DEM mli sunraster file", file=sys.stderr)
        return 5
############################################################ Geocode (resample) DEM 
                                                            # -> mli2 coords
    hgtfile = os.path.join(geodir,masterstr+'.hgt')
    logfile = os.path.join(procdir,'log',
                           'geocode_{0}.log'.format(masterstr))
    if not geocode(lutfine,demseg,str(demwidth),hgtfile,str(width),str(length),'2','0',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the master heightfile", file=sys.stderr)
        return 6
############################################################ Create a height and 
                                                            #intensisty ras of the
                                                            #mli2 data based on DEM
    if not rashgt(hgtfile,mli2,str(width),'-','-','-',reducfac,reducfac,'500',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the DEM mli sunraster file", file=sys.stderr)
        return 6
    return 0

################################################################################
#Get DEM size function
################################################################################
def get_dem_size(demfile):
    """ Extracts the DEM width and length from parameter file
    """
    width = grep1('width:',demfile).split(':')[1].strip()
    length = grep1('nlines:',demfile).split(':')[1].strip()
    return [int(width),int(length)]

################################################################################
#Mosiac rslc
################################################################################
def mosaic_rslc(procdir,secondarydate,masterdate,rglks,azlks,swathlist):
    """
    Wraps around SLC_mosaic_S1_TOPS - to mosaic subswathes into a single rslc
    """
    masterrslcdir = os.path.join(procdir,'RSLC',masterdate.strftime('%Y%m%d'))
    secondaryrslcdir = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'))
    #master tab file
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'_tab')
    masterfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(masterslctab,masterfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the master tab file...')
        return 1
    #secondary slc tab file
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'_tab')
    secondaryfilename = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(secondaryrslctab,secondaryfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the secondary tab file...')
        return 1
    logfile = os.path.join(procdir,'log',"mosaic_rslc_{0}.log".format(secondarydate.strftime('%Y%m%d')))
    if SLC_mosaic_S1_TOPS(secondaryrslctab,secondaryfilename,rglks,azlks,logfile,mastertab=masterslctab):
        return 0
    else:
        return 1

################################################################################
#Rebuild mosaiced rslc
################################################################################
def rebuild_rslc(procdir,secondarydate,masterdate,rglks,azlks):
    """
    Recreates (mosaics) a rslc from the subswathe rslc's iff the secondary rslc doesn't
    exist. 
    """
    masterrslcdir = os.path.join(procdir,'RSLC',masterdate.strftime('%Y%m%d'))
    secondaryrslcdir = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'))
    masterIWRSLC = glob(masterrslcdir+masterdate.strftime('/%Y%m%d.IW[1-3].rslc'))
    secondaryIWRSLC = glob(secondaryrslcdir+secondarydate.strftime('/%Y%m%d.IW[1-3].rslc'))
    secondaryrslc = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d.rslc'))
    if os.path.exists(secondaryrslc):
        print("secondary rslc already exists")
        return 3
    if masterIWRSLC and secondaryIWRSLC:
        swathlist = list()
        for siwr in secondaryIWRSLC:
            mtch = re.search(r'.*(IW[1-3]).*',siwr)
            swathlist.append(mtch.groups()[0])
        swathlist.sort()
        if mosaic_rslc(procdir,secondarydate,masterdate,rglks,azlks,swathlist):
            return 1
        else:
            print("Succesfully rebuilt rslc from subswath rslcs")
            return 0
    else:
        print("Could not find master or secondary IW*.rslc, to remosaic")
        return 2

################################################################################
#get_mli_size function
################################################################################
def get_mli_size(mlifile):
    """ Extracts the DEM width and length from parameter file
    """
    width = grep1('range_samples:',mlifile).split(':')[1].strip()
    length = grep1('azimuth_lines:',mlifile).split(':')[1].strip()
    return [int(width),int(length)]

################################################################################
# Co-register secondary function
################################################################################
#def coreg_secondary_common(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id):
def coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3tab,qualityfile,crop = False):
    if not crop:
        croptext=''
        geodir = os.path.join(procdir,'geo')
        masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'_tab')
    else:
        croptext='_crop_'+secondarydate.strftime('%Y%m%d')
        geodir = os.path.join(secondaryrslcdir,'geo')
        masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'crop_tab')
    mastermli = os.path.join(masterrslcdir,
                             masterdate.strftime('%Y%m%d')+croptext+'.rslc.mli')
    #master mli param file path
    mastermlipar = os.path.join(masterrslcdir,
                             masterdate.strftime('%Y%m%d')+croptext+'.rslc.mli.par')
    [mliwidth,mlilength]=get_mli_size(mastermlipar)
    #master param file path
    masterpar = os.path.join(masterrslcdir,
                             masterdate.strftime('%Y%m%d')+croptext+'.rslc.par')
    masterslcfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+croptext+'.rslc')
    #secondary mli param file path
    secondarymlipar = os.path.join(secondaryslcdir,
                            secondarydate.strftime('%Y%m%d')+'.slc.mli.par')
    #master param file path
    secondarypar = os.path.join(secondaryslcdir,
                            secondarydate.strftime('%Y%m%d')+'.slc.par')
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    #DEM height file
    demhgt = os.path.join(geodir,masterdate.strftime('%Y%m%d')+croptext+'.hgt')
    #lookup table path
    lut = os.path.join(secondaryrslcdir,
                       masterdate.strftime('%Y%m%d')+'_'+
                       secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
    logfile = os.path.join(procdir,'log','rdc_trans_'+
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.log')
    #create lookup table from master and secondary mli par and master height file
    print('Performing the geometric coregistration...')
    if not rdc_trans(mastermlipar,demhgt,secondarymlipar,lut,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during geometric coregistration.", file=sys.stderr)
        return 2
    ###########################################################################################################
    #ML: to reflect gamma 'recipe' from 20181130 (and previous but.. still not reflected version)
    # we will iterate already the mli-based improvements to reach 0.01 px
    pair = os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d'))
    #offset parameter file path
    offfile = pair+'.off'
    dofffile = pair+'.doff'
    #correction of offset estimation samples (max 64x64)
    [width,length]=get_mli_size(masterpar)
    rs=round(int(width)/64)
    az=round(int(length)/64)
    rstep = 64 if 64 > rs else rs
    azstep= 32 if 32 > az else az
    #setting logfile and going on
    logfile_offset = os.path.join(procdir,'log','create_offset_'+
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.log')
    if not create_offset(masterpar,secondarypar,offfile,str(gc.rglks),
                         str(gc.azlks),logfile_offset):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the offset file.", file=sys.stderr)
        return 4
    with open(qualityfile, "a") as myfile:
            myfile.write("Improvement of coregistration offset using intensity cross-correlation:\n")
    #Will process it only once - testing showed that more iterations cause only an extra iteration in ESD
    print("Offset refinement using intensity cross-correlation")
    #    print("Offset refinement - iteration "+str(it))
    shutil.copyfile(offfile,offfile+'.start')
    print('Resampling image...')
    #print('(ETA 18 minutes)')
    if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,masterslctab,
                                     masterpar,lut,mastermlipar,secondarymlipar,
                                     offfile+'.start',secondaryrslctab,secondaryrfilename,
                                     secondaryrfilename+'.par',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong resampling the secondary SLC", file=sys.stderr)
        return 3
    #we are using some temporary dofffile here, not sure why but was in gamma..
    if os.path.exists(dofffile): os.remove(dofffile)
    if not create_offset(masterpar,secondaryrfilename+'.par',dofffile,str(gc.rglks),
                     str(gc.azlks),logfile_offset):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the offset file.", file=sys.stderr)
        return 4
    #we do offset tracking between SLC images using intensity cross-correlation
    logfile = os.path.join(procdir,'log','offset_pwr_tracking_'+
                       masterdate.strftime('%Y%m%d')+'_'+
                       secondarydate.strftime('%Y%m%d')+'.log')
    #2 minutes
    if not offset_pwr_tracking(masterslcfilename,secondaryrfilename,masterpar,secondaryrfilename+'.par',
                     dofffile,pair,rstep,azstep,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong with offset tracking.", file=sys.stderr)
        return 4
    #then we do offset fitting (gamma recommends offset_fit and not offset_fitm)
    if not offset_fit(pair,dofffile,pair+'.off.out'):
        print("\nError:", file=sys.stderr)
        print("Something went wrong with offset fitting.", file=sys.stderr)
        return 4
    fittmp = grep1('final model fit std. dev.',pair+'.off.out')
    range_stdev = float(fittmp.split(':')[1].split()[0])
    azimuth_stdev = float(fittmp.split(':')[2])
    daztmp = grep1('azimuth_offset_polynomial:',dofffile)
    drtmp = grep1('range_offset_polynomial:',dofffile)
    #daz10000 = int(float(daztmp.split()[1])*10000)
    daz = float(daztmp.split()[1])
    daz_mli = daz/gc.azlks
    dr = float(drtmp.split()[1])
    dr_mli = dr/gc.rglks
    #    with open(pair+'.refinement.iteration.'+str(it), "w") as myfile:
    #        myfile.write("dr_mli: "+str(dr_mli)+"    daz_mli: "+str(daz_mli))
    if os.path.exists(pair+'.diff_par'): os.remove(pair+'.diff_par')
    logfile = os.path.join(procdir,'log',
                   'create_diff_par_'+
                   masterdate.strftime('%Y%m%d')+'_'+
                   secondarydate.strftime('%Y%m%d')+'.log')
    #this indeed looks weird, but probably is only a gamma 'trick' to create a zero-filled template
    #ETA 1 minute
    if not create_diff_par(mastermlipar,mastermlipar,pair+'.diff_par','1','0',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the DIFF parameter file creation", file=sys.stderr)
        return 3
    #shutil.copyfile(pair+'.diff_par',pair+'.diff_par.'+str(it))
    if not set_value(pair+'.diff_par',pair+'.diff_par',"range_offset_polynomial",
                   str(dr_mli)+"   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00"):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the range value setting", file=sys.stderr)
        return 3
    if not set_value(pair+'.diff_par',pair+'.diff_par',"azimuth_offset_polynomial",
                   str(daz_mli)+"   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00"):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during the azimuth value setting", file=sys.stderr)
        return 3
    shutil.move(lut,lut+'.orbitonly')
    logfile = os.path.join(procdir,'log',
                   'gc_map_fine_{0}.log'.format(masterdate.strftime('%Y%m%d')))
    #ETA 1 minute
    if not gc_map_fine(lut+'.orbitonly',str(mliwidth),pair+'.diff_par',lut,'1',logfile):
        # Error in lookup table refining
        print("\nError:", file=sys.stderr)
        print("Something went wrong refining the lookup table.", file=sys.stderr)
        return 4
    with open(qualityfile, "a") as myfile:
        myfile.write("intensity_matching: "+str(daz)+" "+str(dr)+" "+str(daz_mli)+" "+str(dr_mli)+" (daz dr  daz_mli dr_mli) \n")
        myfile.write("intensity_matching: "+str(azimuth_stdev)+" "+str(range_stdev) +"  (azi/rg std dev) \n")
    #
    # Iterative improvement of azimuth refinement using spectral diversity method
    #
    #
    ####### These lines may be used just once? Only for master, before all the coregs start
    mazpoly=os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'.az_ovr.poly')
    if os.path.exists(mazpoly): os.remove(mazpoly)
    logfile = os.path.join(procdir,'log',
                   'S1_poly_overlap_{0}.log'.format(masterdate.strftime('%Y%m%d')
                   +'_'+secondarydate.strftime('%Y%m%d')))
    #ETA 1 min
    if not S1_poly_overlap(masterslctab,str(gc.rglks),str(gc.azlks),mazpoly,'1',logfile):
        # Error in lookup table refining
        print("\nError:", file=sys.stderr)
        print("Something went wrong using S1_poly_overlap", file=sys.stderr)
        return 4
    mazovr=os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'.az_ovr')
    logfile = os.path.join(procdir,'log',
                   'polymath_{0}.log'.format(masterdate.strftime('%Y%m%d')
                   +'_'+secondarydate.strftime('%Y%m%d')))
    if not poly_math(mastermli,mazovr,str(mliwidth),mazpoly,logfile):
        # Error in lookup table refining
        print("\nError:", file=sys.stderr)
        print("Something went wrong using poly_math", file=sys.stderr)
        return 4
    # maybe should be here?
    logfile = os.path.join(procdir,'log',
                   'raspwr_{0}.log'.format(masterdate.strftime('%Y%m%d')
                   +'_'+secondarydate.strftime('%Y%m%d')))
    #ETA 2 minutes
    if not raspwr(mazovr,str(mliwidth),'1','1',mazovr+'.ras',logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong using raspwr", file=sys.stderr)
        return 4
    lutazovr=os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'.lt.az_ovr')
    logfile = os.path.join(procdir,'log',
                   'mask_class_{0}.log'.format(masterdate.strftime('%Y%m%d')
                   +'_'+secondarydate.strftime('%Y%m%d')))
    if not mask_class(mazovr+'.ras',lut,lutazovr,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong using mask_class", file=sys.stderr)
        return 4
    ####### end of what should be done only for master
    #
    #
    #
    daz10000=10000
    it=0
    itmax=5
    #firstpass=True
    firstpass=False
    with open(qualityfile, "a") as myfile:
            myfile.write("Iterative improvement of refinement offset azimuth overlap regions:\n")
    # iterate while azimuth correction >= 0.0005 SLC pixel
    daz_total=0
    #...following condition - should include also that the prev is not same as now
    #and (daz_total != daz_total + daz)
    #and (daz != 0)
    while (daz10000 > 5 or daz10000 < -5) and (it < itmax):
        it += 1
        #first write the previous iteration (or pwr_tracking) to the qualityfile
        with open(qualityfile, "a") as myfile:
            myfile.write("az_ovr_iteration_"+str(it)+": "+str(daz)+" (daz in SLC pixel)\n")
        #get the total daz value (w.r.t. image resampled after orbit-based coreg = rdc_trans)
        daz_total = daz_total + daz
        print('offset refinement using spectral diversity in azimuth overlap region iteration '+str(it))
        shutil.copyfile(offfile,offfile+'.start')
        logfile_interp_lt2 = os.path.join(procdir,'log',
                   'SLC_interp_lt_ScanSAR.{0}.2.out'.format(secondarydate.strftime('%Y%m%d')))
        #ETA 25 min
        print('..resampling')
        if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,masterslctab,
                                     masterpar,lutazovr,mastermlipar,secondarymlipar,
                                     offfile+'.start',secondaryrslctab,secondaryrfilename,
                                     secondaryrfilename+'.par',logfile_interp_lt2):
            print("\nError:", file=sys.stderr)
            print("Something went wrong resampling the secondary SLC", file=sys.stderr)
            return 3
        offazovrout=offfile+'.az_ovr.'+str(it)+'.out'
        #note that the secondary3tab is already set - and is empty string if should not be used
        if firstpass:
                    #do one iteration of subswath correction...:
            print('..getting offsets using spectral diversity (subswath overlap)')
            print('(this process generates a lot of errors but do not worry - this is normal)')
            logfile = os.path.join(procdir,'log','S1_coreg_overlap_'+
                                       masterdate.strftime('%Y%m%d')+'_'+
                                       secondarydate.strftime('%Y%m%d')+'.'+str(it)+'.log')
            #note that the secondary3tab is already set - and is empty string if should not be used
            #ETA 12 min ???
            if not S1_coreg_subswath_overlap(masterslctab,secondaryrslctab,masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d'),
                                                offfile+'.start',offfile,secondary3tab,offazovrout):
                print("\nError:", file=sys.stderr)
                print("Something went wrong during the first offset refinement using spectral diversity.", file=sys.stderr)
                return 4
            firstpass=False
        else:
            print('..getting offsets using spectral diversity...')
            logfile = os.path.join(procdir,'log','S1_coreg_overlap_'+
                                   masterdate.strftime('%Y%m%d')+'_'+
                                   secondarydate.strftime('%Y%m%d')+'.'+str(it)+'.log')
            if not S1_coreg_overlap(masterslctab,secondaryrslctab,masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d'),
                                                offfile+'.start',offfile,secondary3tab,offazovrout):
                print("\nError:", file=sys.stderr)
                print("Something went wrong during the offset refinement using spectral diversity.", file=sys.stderr)
                return 4
        daztmp = grep1('azimuth_pixel_offset',offazovrout)
        daz = float(daztmp.split()[1])
        daz10000 = int(daz*10000)
        shutil.copyfile(offfile,offfile+'.az_ovr.'+str(it))
    with open(qualityfile, "a") as myfile:
            myfile.write("Total azimuth offset (w.r.t. image resampled after rdc_trans): "+str(daz_total)+" (daz in SLC pixel)\n")
    #resample full data set
    print('Resampling the full data set')
    logfile_interp_lt3 = os.path.join(procdir,'log',
                   'SLC_interp_lt_ScanSAR.{0}.3.out'.format(secondarydate.strftime('%Y%m%d')))
    if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,masterslctab,
                                 masterpar,lut,mastermlipar,secondarymlipar,
                                 offfile,secondaryrslctab,secondaryrfilename,
                                 secondaryrfilename+'.par',logfile_interp_lt3):
        print("\nError:", file=sys.stderr)
        print("Something went wrong resampling the secondary SLC", file=sys.stderr)
        return 3
#########################################################################
    #Do the RSLC mosaic
    logfilename = os.path.join(procdir,'log','SLC_mosaic_S1_TOPS_'+
                               secondarydate.strftime('%Y%m%d')+
                               '.log')
    if not SLC_mosaic_S1_TOPS(secondaryrslctab,secondaryrfilename,gc.rglks,gc.azlks,logfilename,mastertab=masterslctab):
        print('Something went wrong mosaicing subswaths '\
                'together. Log file {0}. Continuing with next acquisition '\
                'date.'.format(logfilename), file=sys.stderr)
        return 3
    #Multilook (average) resampled slc
    logfilename =  os.path.join(procdir,'log',
                                        'multilookRSLC_{0}_crop.log'.format(
                                            secondarydate.strftime('%Y%m%d')))
    multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
            secondarydate.strftime('%Y%m%d'),gc.rglks,gc.azlks,secondaryrslcdir,logfilename)
    rc = os.system(multicall)
    if rc != 0:
        print('Something went wrong multilooking the '\
                'resampled secondary image. Log file {0}. Continuing with '\
                'next acquisition date.'.format(logfilename), file=sys.stderr)
    return rc

def coreg_secondary(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id):
    """ Coregister and resample secondary to master geometry
    """
    print('\nCoregistering secondary {0}...'.format(secondarydate.date()))
    #get/create secondary slc directory paths
    secondaryslcdir = os.path.join(slcdir,secondarydate.strftime('%Y%m%d'))
    secondaryrslcdir = os.path.join(rslcdir,secondarydate.strftime('%Y%m%d'))
    if os.path.exists(secondaryrslcdir):
        shutil.rmtree(secondaryrslcdir)
    os.mkdir(secondaryrslcdir)
    #Create lock file for coregistration
    secondaryLockFile = secondaryrslcdir+secondarydate.strftime('/%Y%m%d.lock')
    open(secondaryLockFile,'a').close() # OSX doesn't like os.mknod
    #master slc paths
    masterslcdir = os.path.join(slcdir,masterdate.strftime('%Y%m%d'))
    masterrslcdir = os.path.join(rslcdir,masterdate.strftime('%Y%m%d'))
    #calc diff date
    masterdiff = abs(secondarydate.date()-masterdate)
    print("master difference is {0}".format(masterdiff))
    #create secondary diff list
    procsecondarylist = [s for s in os.listdir(rslcdir) if 
            s != masterdate.strftime( '%Y%m%d') and s != secondarydate.strftime('%Y%m%d')]
    print("Found secondarys ... {0}".format(procsecondarylist))
    procsecondarydiff = [dt.datetime.strptime(s,'%Y%m%d')-secondarydate for s in
                                                                    procsecondarylist]
    # print "proc secondary diffs {0}".format(procsecondarydiff)
    #get secondary bursts
    secondarybursts = lq.get_frame_bursts_on_date(framename,secondarydate)
    #get master bursts
    masterbursts = lq.get_frame_bursts_on_date(framename,masterdate)
############################################################ Find nearest (date) coregestered secondary (already processed secondary) to use as auxiliary
    cond = True
    while cond: #sweep through processed secondarys till an appropriate aux is found, or till no processed secondary available
        if procsecondarydiff: # other secondarys have been processed
            if np.min(np.abs(procsecondarydiff)) < masterdiff and np.min(
                    np.abs(procsecondarydiff)) > dt.timedelta(0): 
                # secondarys closer than master
                secondary3ix = np.argsort(np.abs(procsecondarydiff))[0]
                secondary3date = dt.datetime.strptime(procsecondarylist[secondary3ix],'%Y%m%d')
                print("found potential aux secondary date {0}".format(secondary3date))
                secondary3rslcdir = os.path.join(rslcdir,secondary3date.strftime('%Y%m%d'))
                print(secondarybursts)
                print(masterbursts)
                secondary3bursts = masterbursts
                #secondary3bursts = lq.get_frame_bursts_on_date(framename,secondary3date)
                if os.path.exists(secondary3rslcdir+secondary3date.strftime('/%Y%m%d.lock')):
                        print("found lock {0}, not using date".format(secondary3date))
                if glob(secondary3rslcdir+'/*.IW[1-3].rslc') and not os.path.exists(secondary3rslcdir+secondary3date.strftime('/%Y%m%d.lock')):
                    missing = False
                    for sb in secondarybursts:
                        if not sb in secondary3bursts:
                            missing = True # aux secondary does not have all of secondary bursts
                else:
                    missing = True
                if missing: # Remove missing burst secondary from list and try again
                    procsecondarylist.pop(secondary3ix)
                    procsecondarydiff.pop(secondary3ix)
                    print("not valid as aux secondary")
                else: # Accept secondary
                    print("using aux secondary {0}".format(secondary3date))
                    cond = False
            else: # No secondarys closer than master
                secondary3date = ''
                print("no aux secondary used")
                cond = False
        else: # No secondarys processed yet, or none left in list
            secondary3date = '' #don't use aux secondary.
            print("no aux secondary used")
            cond = False
    #Get sorted list of swaths
    swathlist = [x[0].split('_')[1] for x in masterbursts]
    swathlist = set(swathlist)
    swathlist = list(swathlist)
    swathlist.sort()
    #Check for bursts missing in secondarys but present in master
    missingbursts = []
    for mb in masterbursts:
        if not mb in secondarybursts:
            missingbursts.append(mb)
############################################################ Create input tab files
    #master tab file
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'_tab')
    masterfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(masterslctab,masterfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the master tab file...')
        return 1
    #secondary slc tab file
    secondaryslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'_tab')
    secondaryfilename = os.path.join(secondaryslcdir,secondarydate.strftime('%Y%m%d')+'.slc')
    rc, msg = make_SLC_tab(secondaryslctab,secondaryfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the secondary tab file...')
        return 1
    #resampled secondary slc tab file
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    secondaryrfilename = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(secondaryrslctab,secondaryrfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the secondary resampled tab file...')
        return 1
    #auxillary secondary tab file -> used for refinement passes
    if secondary3date:
        secondary3tab = os.path.join(procdir,'tab',secondary3date.strftime('%Y%m%d_tab'))
        secondary3filename = os.path.join(rslcdir,
                                          secondary3date.strftime('%Y%m%d'),
                                          secondary3date.strftime('%Y%m%d')+'.rslc')
        rc, msg = make_SLC_tab(secondary3tab,secondary3filename,swathlist)
        if rc > 0:
            print('Something went wrong creating the auxiliary secondary tab file...')
            return 1
    else:
        secondary3tab = ''
############################################################ Geometric coregistration
    qualityfile=os.path.join(procdir,'log','coreg_quality_'+
                              masterdate.strftime('%Y%m%d')+'_'+
                              secondarydate.strftime('%Y%m%d')+'.log')
    if secondary3date:
        with open(qualityfile, "a") as myfile:
            myfile.write("Spectral diversity estimation will be performed through near RSLC: "+secondary3date.strftime('%Y%m%d')+"\n")
    #if no missing bursts....
    #missingbursts = False
    if not missingbursts:
        print('All bursts available, no recropping of master necessary...')
        #coreg_secondary_common(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id)
        coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3tab,qualityfile)
    else:
############################################################ Crop master to fit with smaller secondary
        # this solution was working also with the 20181130 gamma codes. Keeping as it is..
        print('Missing bursts at either or both ends of the scene, recropping '\
                'master, and auxiliary secondary if necessary...')
        with open(qualityfile, "a") as myfile:
            myfile.write("There were missing bursts. Related coreg routine was used \n")
        masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')
                                                                            +'_tab')
        masterslcfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                            +'.rslc')
        croptext = '_crop_'+secondarydate.strftime('%Y%m%d')
        croptab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+croptext+
                                                                        '_tab')
        cropfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                        +croptext+'.rslc')
    #loop through swaths
        for iw in ['IW1','IW2','IW3']:
        #get master and secondary bursts
            iwthisburst_m = sorted([b[0] for b in masterbursts if iw in b[0]])
            iwthisburst_s = sorted([b[0] for b in secondarybursts if iw in b[0]])
        #find indices which match secondary bursts
            iwstart = iwthisburst_m.index(iwthisburst_s[0])+1
            iwstop = iwthisburst_m.index(iwthisburst_s[-1])+1
        #Create master slc tab file
            rc, msg = make_SLC_tab(masterslctab,masterslcfilename,[iw])
            if rc > 0:
                print('Something went wrong creating the master tab file...')
                return 1
        #create a corresponding cropped master slc tab file
            rc, msg = make_SLC_tab(croptab,cropfilename,[iw])
            if rc > 0:
                print('Something went wrong creating the cropped master tab file...')
                return 1
            bursttab = os.path.join( procdir,'tab', 'master'+croptext+'_{0}_burst_tab'.format( iw ) )
            rc, msg = make_burst_tab( bursttab, iwstart, iwstop)
            if rc > 0:
                print('\nProblem creating burst '\
                                    'tab {0} for date {1}. Error '\
                                    'message:'\
                                    '\n {2}'\
                                    '\nContinuing with next '\
                                    'date.'.format( bursttab, 
                                            date, msg ), file=sys.stderr)
                return 2
            logfilename = os.path.join(procdir,'log','SLC_copy_S1_TOPS_'+
                                       masterdate.strftime('%Y%m%d')+
                                       croptext+'.log')
        #copy out bursts which are relevant to the cropped master
            if SLC_copy_S1_TOPS(masterslctab,croptab,bursttab,'',procdir,
                                                                    logfilename):
                print("\nError:", file=sys.stderr)
                print("Something went wrong recropping the master SLC", file=sys.stderr)
                return 5
        #if auxiliary secondary is present, crop master to it as well
            secondary3_croptab = ''
            if secondary3date:
                iwthisburst_s3 = sorted([b[0] for b in secondary3bursts if iw in b[0]])
                iwthisburst_s = sorted([b[0] for b in secondarybursts if iw in b[0]])
        #find burst indices which correspond to secondary limits
                iwstart = iwthisburst_s3.index(iwthisburst_s[0])+1
                iwstop = iwthisburst_s3.index(iwthisburst_s[-1])+1
        #create aux secondary tab file
                secondary3slctab = os.path.join(procdir,'tab',secondary3date.strftime('%Y%m%d')
                                                                                +'_tab')
                secondary3slcfilename = os.path.join(secondary3rslcdir,
                                    secondary3date.strftime('%Y%m%d')+'.rslc')
                rc, msg = make_SLC_tab(secondary3slctab,secondary3slcfilename,[iw])
                if rc > 0:
                    print('Something went wrong creating the auxiliary secondary tab file...')
                    return 1
            #create a corresponding crop tab file for aux secondary
                secondary3_croptab = os.path.join(procdir,'tab',
                                secondary3date.strftime('%Y%m%d')+croptext+'_tab')
                secondary3_cropfilename = os.path.join(secondary3rslcdir,
                                secondary3date.strftime('%Y%m%d')+croptext+'.rslc')
                rc, msg = make_SLC_tab(secondary3_croptab,secondary3_cropfilename,[iw])
                if rc > 0:
                    print('Something went wrong creating the cropped '\
                                        'auxiliary secondary tab file...')
                    return 1
                logfilename = os.path.join(procdir,'log','SLC_copy_S1_TOPS_'+
                                           secondary3date.strftime('%Y%m%d')+
                                           croptext+'.log')
                bursttab = os.path.join( procdir,'tab', 'master_aux'+croptext+'_{0}_burst_tab'.format( iw ) )
                rc, msg = make_burst_tab( bursttab, iwstart, iwstop)
                if rc > 0:
                    print('\nProblem creating burst '\
                                        'tab {0} for date {1}. Error '\
                                        'message:'\
                                        '\n {2}'\
                                        '\nContinuing with next '\
                                        'date.'.format( bursttab, 
                                                date, msg ), file=sys.stderr)
                    return 2
        #copy out relevent bursts in master to aux secondarytab??? is it correct (Nick)??
                if SLC_copy_S1_TOPS(masterslctab,secondary3_croptab,
                                   bursttab,'',procdir,logfilename):
                    print("\nError:", file=sys.stderr)
                    print("Something went wrong recropping the master SLC", file=sys.stderr)
                    return 5
        #mosaic cropped files
        logfilename = os.path.join(procdir,'log','SLC_mosaic_S1_TOPS_'+
                                   masterdate.strftime('%Y%m%d')+
                                   '_{0}'+croptext+'.log'.format(iw))
        rc, msg = make_SLC_tab(croptab,cropfilename,swathlist)
        if not SLC_mosaic_S1_TOPS(croptab,cropfilename,gc.rglks,gc.azlks,logfilename):
            print('Something went wrong mosaicing subswaths '\
                    'together. Log file {0}. Continuing with next acquisition '\
                    'date.'.format(logfilename), file=sys.stderr)
            return 3
        if secondary3date:
            rc, msg = make_SLC_tab(secondary3_croptab,secondary3_cropfilename,swathlist)
            if not SLC_mosaic_S1_TOPS(secondary3_croptab,secondary3_cropfilename,gc.rglks,gc.azlks,logfilename):
                print('Something went wrong mosaicing subswaths '\
                        'together. Log file {0}. Continuing with next acquisition '\
                        'date.'.format(logfilename), file=sys.stderr)
                return 3
        #multilook (average) cropped data
        logfilename =  os.path.join(procdir,'log',
                            'multilookRSLC_{0}'+croptext+'.log'.format(
                                masterdate.strftime('%Y%m%d')))
        multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
                masterdate.strftime('%Y%m%d')+croptext,gc.rglks,gc.azlks,
                masterrslcdir,logfilename)
        rc = os.system(multicall)
        if rc != 0:
            print('Something went wrong multilooking the '\
                    'merged image. Log file {0}. Continuing with next '\
                    'acquisition date.'.format(logfilename), file=sys.stderr)
    #create file paths
        geocropdir = os.path.join(secondaryrslcdir,'geo')
        os.mkdir(geocropdir)
        demdir = os.path.join(procdir,'DEM')
        rc = geocode_dem(masterrslcdir,geocropdir,demdir,
                procdir,masterdate.strftime('%Y%m%d')+croptext,gc.outres)
    #finally the coregistration itself
        coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3tab,qualityfile,True)
####
############################################################ Pad cropped data
        print('Padding coregistered data to the original master extent')
        azoffsetcall = ['master2mastercrop_offset.sh',
                        os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d')),
                        'rslc',
                        os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d'))+croptext,
                        'rslc']
        azoffset = subp.check_output(azoffsetcall).strip()
        azoffset = azoffset.decode('ascii')
        #print(str(azoffset))
        #this can be done through rslc2rslc.py 
        rslccall = ['rslc2rslc.sh',
                    os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d')),
                    os.path.join(secondaryrslcdir,
                                     secondarydate.strftime('%Y%m%d')),
                    str(azoffset)]
        rc = subp.check_call(rslccall)
        if rc > 0:
            print("\nError:", file=sys.stderr)
            print("Something went wrong zero padding cropped RSLC.", file=sys.stderr)
            return 4

        logfilename =  os.path.join(procdir,'log',
                                            'multilookRSLC_{0}'+croptext+'.log'.format(
                                                secondarydate.strftime('%Y%m%d')))

    #multilook cropped padded data
        multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
                secondarydate.strftime('%Y%m%d'),gc.rglks,gc.azlks,secondaryrslcdir,logfilename)
        rc = os.system(multicall)
        if rc != 0:
            print('Something went wrong multilooking the resampled secondary image. Log file {0}. Continuing with next acquisition date.'.format(logfilename), file=sys.stderr)

############################################################ remove lock file
    os.remove(secondaryLockFile)

############################################################ Update job database (if not in batch mode)
    # Populate the RSLC table with the location of the new secondary RSLC
    print("RSLC succesfully made, now to write to RSLC table...")
    print("job_id: %d" % job_id)


    if job_id != -1:
        print('Attempting to input new rslc secondary product')
        lq.set_new_rslc_product(job_id,secondarydate.strftime('%Y%m%d'),
                                masterrslcdir+'/'+masterdate.strftime('%Y%m%d')+'.rslc',
                                secondarydate.strftime('%Y%m%d') + '.rslc', secondaryrslcdir)

    return 0

################################################################################
# Re-Co-register secondary function
################################################################################
def recoreg_secondary(secondarydate,slcdir,rslcdir,masterdate,framename,procdir,lq):
    """ Recoregister and resample secondary to master geometry. This assumes lookup
    tables have already been created.
    """
    print('\nRecoregistering secondary {0}...'.format(secondarydate.date()))
    
    #get/create secondary slc directory paths
    secondaryslcdir = os.path.join(slcdir,secondarydate.strftime('%Y%m%d'))
    secondaryrslcdir = os.path.join(rslcdir,secondarydate.strftime('%Y%m%d'))
    if not os.path.exists(secondaryrslcdir):
        return 6 # secondary rslc dir doesn't exist!!

    #Create lock file for coregistration
    secondaryLockFile = secondaryrslcdir+secondarydate.strftime('/%Y%m%d.lock')
    open(secondaryLockFile,'a').close() # OSX doesn't like os.mknod

    #master slc paths
    masterslcdir = os.path.join(slcdir,masterdate.strftime('%Y%m%d'))
    masterrslcdir = os.path.join(rslcdir,masterdate.strftime('%Y%m%d'))

    #get secondary bursts
    secondarybursts = lq.get_frame_bursts_on_date(framename,secondarydate)
    #get master bursts
    masterbursts = lq.get_frame_bursts_on_date(framename,masterdate)
    #Get sorted list of swaths
    swathlist = [x[0].split('_')[1] for x in masterbursts]
    swathlist = set(swathlist)
    swathlist = list(swathlist)
    swathlist.sort()

    #Check for bursts missing in secondarys but present in master
    missingbursts = []
    for mb in masterbursts:
        if not mb in secondarybursts:
            missingbursts.append(mb)


############################################################ Create input tab files

    #master tab file
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'_tab')
    masterfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(masterslctab,masterfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the master tab file...')
        return 1
        
    #secondary slc tab file
    secondaryslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'_tab')
    secondaryfilename = os.path.join(secondaryslcdir,secondarydate.strftime('%Y%m%d')+'.slc')
    rc, msg = make_SLC_tab(secondaryslctab,secondaryfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the secondary tab file...')
        return 1

    #resampled secondary slc tab file
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    secondaryrfilename = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.rslc')
    rc, msg = make_SLC_tab(secondaryrslctab,secondaryrfilename,swathlist)
    if rc > 0:
        print('Something went wrong creating the secondary resampled tab file...')
        return 1

    pair = os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d'))
    #offset parameter file path
    offfile = pair+'.off'
    refine2file = offfile+'.refine2'
############################################################ Geomatric coregistration
    #if no missing bursts....
    #missingbursts = False
    if not missingbursts:
        print('All bursts available, no recropping of master necessary...')
    #master mli param file path
        mastermlipar = os.path.join(masterslcdir,
                                 masterdate.strftime('%Y%m%d')+'.slc.mli.par')
    #master param file path
        masterpar = os.path.join(masterslcdir,
                                 masterdate.strftime('%Y%m%d')+'.slc.par')
    #secondary mli param file path
        secondarymlipar = os.path.join(secondaryslcdir,
                                secondarydate.strftime('%Y%m%d')+'.slc.mli.par')
    #master param file path
        secondarypar = os.path.join(secondaryslcdir,
                                secondarydate.strftime('%Y%m%d')+'.slc.par')
    #DEM height file
        demhgt = os.path.join(procdir,'geo',masterdate.strftime('%Y%m%d')+'.hgt')
    #lookup table path
        lut = os.path.join(secondaryrslcdir,
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
        if not os.path.exists(lut):
            return 7 # Couldn't find previous look up table
        logfile = os.path.join(procdir,'log','rdc_trans_'+
                               masterdate.strftime('%Y%m%d')+'_'+
                               secondarydate.strftime('%Y%m%d')+'.log')

        print('Resampling image (again)...')
        if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,masterslctab,
                                     masterpar,lut,mastermlipar,secondarymlipar,
                                     refine2file,secondaryrslctab,secondaryrfilename,
                                     secondaryrfilename+'.par',logfile):
            print("\nError:", file=sys.stderr)
            print("Something went wrong resampling the secondary SLC", file=sys.stderr)
            return 3
        #Multilook (average) resampled slc
        logfilename =  os.path.join(procdir,'log',
                                            'multilookRSLC_{0}_crop.log'.format(
                                                secondarydate.strftime('%Y%m%d')))
        multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
                secondarydate.strftime('%Y%m%d'),gc.rglks,gc.azlks,secondaryrslcdir,logfilename)
        rc = os.system(multicall)
        if rc != 0:
            print('Something went wrong multilooking the '\
                    'resampled secondary image. Log file {0}. Continuing with '\
                    'next acquisition date.'.format(logfilename), file=sys.stderr)

    else:
############################################################ Crop master to fit with smaller secondary
        print('Missing bursts at either or both ends of the scene, recropping '\
                'master, and auxiliary secondary if necessary...')
    #loop through swaths
        for iw in ['IW1','IW2','IW3']:
        #get master and secondary bursts
            iwthisburst_m = sorted([b[0] for b in masterbursts if iw in b[0]])
            iwthisburst_s = sorted([b[0] for b in secondarybursts if iw in b[0]])
        #find indices which match secondary bursts
            iwstart = iwthisburst_m.index(iwthisburst_s[0])+1
            iwstop = iwthisburst_m.index(iwthisburst_s[-1])+1

        #Create master slc tab file
            masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')
                                                                            +'_tab')
            masterslcfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                            +'.rslc')
            rc, msg = make_SLC_tab(masterslctab,masterslcfilename,[iw])
            if rc > 0:
                print('Something went wrong creating the master tab file...')
                return 1
        #create a corresponding cropped master slc tab file
            croptab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+
                                                                        'crop_tab')
            cropfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                        +'_crop.rslc')
            rc, msg = make_SLC_tab(croptab,cropfilename,[iw])
            if rc > 0:
                print('Something went wrong creating the cropped master tab file...')
                return 1

            bursttab = os.path.join( procdir,'tab', 'master_crop_{0}_burst_tab'.format( iw ) )
            rc, msg = make_burst_tab( bursttab, iwstart, iwstop)
            if rc > 0:
                print('\nProblem creating burst '\
                                    'tab {0} for date {1}. Error '\
                                    'message:'\
                                    '\n {2}'\
                                    '\nContinuing with next '\
                                    'date.'.format( bursttab, 
                                            date, msg ), file=sys.stderr)
                return 2
            logfilename = os.path.join(procdir,'log','SLC_copy_S1_TOPS_'+
                                       masterdate.strftime('%Y%m%d')+
                                       '_crop.log')
        #copy out bursts which are relevant to the cropped master
            if SLC_copy_S1_TOPS(masterslctab,croptab,bursttab,'',procdir,
                                                                    logfilename):
                print("\nError:", file=sys.stderr)
                print("Something went wrong recropping the master SLC", file=sys.stderr)
                return 5

        logfilename = os.path.join(procdir,'log','SLC_mosaic_S1_TOPS_'+
                                   masterdate.strftime('%Y%m%d')+
                                   '_{0}_crop.log'.format(iw))

    #mosiac cropped file (does this mean if aux secondary is present we only use that cropped file?)
        rc, msg = make_SLC_tab(croptab,cropfilename,swathlist)
        if not SLC_mosaic_S1_TOPS(croptab,cropfilename,gc.rglks,gc.azlks,logfilename):
            print('Something went wrong mosaicing subswaths '\
                    'together. Log file {0}. Continuing with next acquisition '\
                    'date.'.format(logfilename), file=sys.stderr)
            return 3
        logfilename =  os.path.join(procdir,'log',
                            'multilookRSLC_{0}_crop.log'.format(
                                masterdate.strftime('%Y%m%d')))
    #multilook (average) cropped data
        multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
                masterdate.strftime('%Y%m%d')+'_crop',gc.rglks,gc.azlks,
                masterrslcdir,logfilename)
        rc = os.system(multicall)
        if rc != 0:
            print('Something went wrong multilooking the '\
                    'merged image. Log file {0}. Continuing with next '\
                    'acquisition date.'.format(logfilename), file=sys.stderr)
    #create file paths
        geocropdir = os.path.join(secondaryrslcdir,'geo')
        os.mkdir(geocropdir)
        demdir = os.path.join(procdir,'DEM')
        # rc = geocode_dem(masterrslcdir,geocropdir,demdir,
                # procdir,masterdate.strftime('%Y%m%d')+'_crop',gc.outres)
        
####
#####
        
############################################################ Coregester secondary to master. See no missing bursts code
        mastermlipar = os.path.join(masterrslcdir,
                                 masterdate.strftime('%Y%m%d')+'_crop.rslc.mli.par')
        masterpar = os.path.join(masterrslcdir,
                                 masterdate.strftime('%Y%m%d')+'_crop.slc.par')
        secondarymlipar = os.path.join(secondaryslcdir,
                                secondarydate.strftime('%Y%m%d')+'.slc.mli.par')
        secondarypar = os.path.join(secondaryslcdir,
                                secondarydate.strftime('%Y%m%d')+'.slc.par')
        demhgt = os.path.join(secondaryrslcdir,'geo',masterdate.strftime('%Y%m%d')
                                                                +'_crop.hgt')
        lut = os.path.join(secondaryrslcdir,
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
        if not os.path.exists(lut):
            return 7 # Couldn't find previous look up table
        logfile = os.path.join(procdir,'log','rdc_trans_'+
                               masterdate.strftime('%Y%m%d')+'_'+
                               secondarydate.strftime('%Y%m%d')+'.log')
        print('Resampling image (again)...')
        if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,croptab,
                                     cropfilename+'.par',lut,mastermlipar,
                                     secondarymlipar,
                                     refine2file,secondaryrslctab,secondaryrfilename,
                                     secondaryrfilename+'.par',logfile):
            print("\nError:", file=sys.stderr)
            print("Something went wrong resampling the secondary SLC", file=sys.stderr)
            return 3

        logfilename =  os.path.join(procdir,'log',
                                            'multilookRSLC_{0}.log'.format(
                                                secondarydate.strftime('%Y%m%d')))
        
    
############################################################ Pad cropped data
        azoffsetcall = ['master2mastercrop_offset.sh',
                        os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d')),
                        'rslc',
                        os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d'))+'_crop',
                        'rslc']
        azoffset = subp.check_output(azoffsetcall).strip()

        rslccall = ['rslc2rslc.sh',
                    os.path.join(masterrslcdir,
                                     masterdate.strftime('%Y%m%d')),
                    os.path.join(secondaryrslcdir,
                                     secondarydate.strftime('%Y%m%d')),
                    azoffset]
        rc = subp.check_call(rslccall)
        if rc > 0:
            print("\nError:", file=sys.stderr)
            print("Something went wrong zero padding cropped RSLC.", file=sys.stderr)
            return 4

        logfilename =  os.path.join(procdir,'log',
                                            'multilookRSLC_{0}_crop.log'.format(
                                                secondarydate.strftime('%Y%m%d')))

    #multilook cropped padded data
        multicall = 'multilookRSLC {0} {1} {2} 1 {3} &> {4}'.format(
                secondarydate.strftime('%Y%m%d'),gc.rglks,gc.azlks,secondaryrslcdir,logfilename)
        rc = os.system(multicall)
        if rc != 0:
            print('Something went wrong multilooking the resampled secondary image. Log file {0}. Continuing with next acquisition date.'.format(logfilename), file=sys.stderr)

############################################################ remove lock file
    os.remove(secondaryLockFile)

    return 0
