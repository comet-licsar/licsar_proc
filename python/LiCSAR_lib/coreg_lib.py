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
import pandas as pd

from glob import glob

#Import Gamma functions
from gamma_functions import *
#And import the global configuration
import global_config as gc

################################################################################
#Link master rslc function
################################################################################
def link_master_rslc(masterslcdir, rslcdir, masterdate, lq, job_id, overwrite = True):
    """ Creates RSLC dir and links master SLC images
    """
############################################################Create directories
    rslcdir = os.path.realpath(rslcdir)
    masterslcdir = os.path.realpath(masterslcdir)
    if not os.path.exists(rslcdir):
        os.mkdir(rslcdir)
    masterrslcdir = os.path.join(rslcdir,masterdate.strftime('%Y%m%d'))
    if overwrite:
        if os.path.exists(masterrslcdir):
            shutil.rmtree(masterrslcdir)
    if not os.path.exists(masterrslcdir):
        os.mkdir(masterrslcdir)
############################################################ Iterate through 
                                                        #and syslink master slcs
    filelist = [x for x in os.listdir(masterslcdir) if '{0}.'.format(
                                    masterdate.strftime('%Y%m%d')) in x]
    filelistnew = [x.replace('.slc','.rslc') for x in filelist]
    try:
        for f1,f2 in zip(filelist,filelistnew):
            if not os.path.exists(os.path.join(masterrslcdir,f2)):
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
def geocode_dem(masterslcdir,geodir,demdir,procdir,masterdate,outres = gc.outres, skip_fit = False):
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
    # 2025/03: Stijn Vleugels found solution for multilooking factors causing data in (much) higher than DEM resolution (affecting topo estimation)
    # 1. get ml factors ? or just use outres?
    #calculate oversampling factors for lon/lat
    #ovrfactN = str(-1.0*(demresN/outres))
    # GAMMA requires the ovrfactN to be positive - is it new version? anyway updating:
    ovrfactN = str(np.abs(demresN / outres))
    ovrfactE = str(demresE/outres)
    ovrthres = 1.99 # let's oversample input DEM only if this is at least double lower resolution
    if (float(ovrfactE)>ovrthres) or (float(ovrfactN)>ovrthres):
        print('Oversampling input DEM')
        demin = dem
        deminpar = dempar
        dem = os.path.join(demdir,'dem_crop.ovr.dem')
        dempar = os.path.join(demdir, 'dem_crop.ovr.dem_par')
        cmd = "dem_trans {0} {1} {2} {3} {4} {5} - - - - - >/dev/null 2>/dev/null".format(deminpar, demin, dempar, dem, ovrfactN, ovrfactE)
        rc = os.system(cmd)
        if not os.path.exists(dem):
            print('Some error, try the command yourself:')
            print(cmd)
            print('\n Reverting to the original DEM')
            dem = demin
            dempar = deminpar
        else:
            with open(dempar, 'r') as f:
                for line in f:
                    if 'post_lat' in line:
                        demresN = float(line.split()[1])
                    if 'post_lon' in line:
                        demresE = float(line.split()[1])
            ovrfactN = str(np.abs(demresN / outres))
            ovrfactE = str(demresE / outres)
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
    mli2 = mlipar[:-4]
    if not skip_fit:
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
        #mli2 = mlipar[:-4] #The original master mli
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
    else:
        print('skipping fitting of MLI to DEM to improve geocoding')
        lutfine = lut
        demwidth,demlength = get_dem_size(os.path.join(geodir,'EQA.dem_par'))
    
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


def get_nomissing_rslcs(rslcCache, mstrDate, builtRslcs):
    if type(builtRslcs) == type([]):
        builtRslcs = pd.DataFrame(builtRslcs)
    builtRslcs_nomissing = [] #pd.DataFrame()
    try:
        masterstr = mstrDate.strftime('%Y%m%d')
    except:
        #in case it is already masterstr
        masterstr = mstrDate
    master_rslc = os.path.join(rslcCache, masterstr, masterstr+'.rslc')
    #if os.path.exists(master_rslc):
        #size_master = os.path.getsize(master_rslc)
    size_master_rslcs = 0
    for iwrslc in glob(os.path.join(rslcCache, masterstr, masterstr+'.IW?.rslc')):
        size_iwrslc = os.path.getsize(iwrslc)
        size_master_rslcs = size_master_rslcs + size_iwrslc
    for i,rslcdate in builtRslcs.iterrows():
        try:
            rslcdate_str = pd.Timestamp(rslcdate.values[0]).strftime('%Y%m%d')
        except:
            #to make it work for list of epoch strings
            rslcdate_str = rslcdate.values[0]
        rslcfile = os.path.join(rslcCache, rslcdate_str, rslcdate_str+'.rslc')
        #if os.path.exists(rslcfile):
        #    size_rslc = os.path.getsize(rslcfile)
        #    if size_rslc == size_master:
        #        builtRslcs_nomissing = builtRslcs_nomissing.append(rslcdate)
        size_rslcs = 0
        # let's check sizes if there is no mosaic - e.g. if we unzipped the file from LiCSAR_procdir
        for iwrslc in glob(os.path.join(rslcCache, rslcdate_str, rslcdate_str+'.IW?.rslc')):
            size_iwrslc = os.path.getsize(iwrslc)
            size_rslcs = size_rslcs + size_iwrslc
        if size_rslcs == size_master_rslcs:
            builtRslcs_nomissing.append(rslcdate.values[0]) # = builtRslcs_nomissing.append(rslcdate)
            #builtRslcs_nomissing.loc[len(builtRslcs_nomissing)] = rslcdate # yes... updated pandas removed append. so doing append workaround..
    #else:
    #    print('ERROR - master RSLC mosaic does not exist!')
    return pd.DataFrame(builtRslcs_nomissing)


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
        # coreg was done ok, mosaicked ok, so geocode it now...
        rc = os.system('create_geoctiffs_to_pub.sh -M {0} {1}'.format(os.path.realpath(procdir), secondarydate.strftime('%Y%m%d')))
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
def coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3tab,qualityfile,
                       crop = False, eidp = False, skiphei = gc.skiphei, iter_icc = gc.iter_icc, iter_sd = gc.iter_sd):
    # so far we were using same procedure as original GAMMA's S1_coreg_TOPS
    # the only introduced difference was using intensity cross correlation, but this seems not needed
    # so in order to keep the processing GAMMA-compatible also for future, let's use their original script
    # 
    # the original script is however updated - following changes were done:
    # - the generation of interferogram has been removed
    # - max 2 iterations for intensity matching (up to 0.01 px)
    # - SD correction is to 0.0005 px
    # but otherwise everything is kept same and saved to S1_coreg_TOPS_noifg
    # export OMP_NUM_THREADS=1
    if not crop:
        croptext=''
        geodir = os.path.join(procdir,'geo')
    else:
        croptext='_crop_'+secondarydate.strftime('%Y%m%d')
        geodir = os.path.join(secondaryrslcdir,'geo')
    if secondary3tab:
        secondary3datestr = secondary3tab.split('/')[-1][0:8]+croptext
    else:
        secondary3datestr = ''
    #secondaryrslcdir = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'))
    if not os.path.exists(secondaryrslcdir):
        os.mkdir(secondaryrslcdir)
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+croptext+'_tab')
    #secondaryslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'_tab')
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    demhgt = os.path.join(geodir,masterdate.strftime('%Y%m%d')+croptext+'.hgt')
    masterdatestr = masterdate.strftime('%Y%m%d')+croptext
    secondarydatestr = secondarydate.strftime('%Y%m%d')+croptext
    #pair = os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'_'+
    #                       secondarydate.strftime('%Y%m%d'))
    logfile = os.path.join(procdir,'log','S1_coreg_TOPS_'+masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d')+'.log')
    errfile = os.path.join(procdir,'log','S1_coreg_TOPS_'+masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d')+'.err')
    
    
    #check if we have all IWs! edit tabs if not
    stab_pd = pd.read_csv(secondaryslctab, header = None, sep=' ')
    
    iws = []
    for i, row in stab_pd.iterrows():
        if not os.path.exists(row[0]):
            print('skipping link to non-existing slc file: '+row[0])
            iws.append(os.path.basename(row[0]).split('.')[1])
    if iws:
        masterslctab2 = masterslctab+'.'+secondarydate.strftime('%Y%m%d')+'.noiw'
        secondaryslctab2 = secondaryslctab+'.noiw'
        secondaryrslctab2 = secondaryrslctab+'.noiw'
        if secondary3tab:
            secondary3tab2 = secondary3tab+'.noiw'
            shutil.copy(secondary3tab,secondary3tab2)
        shutil.copy(masterslctab,masterslctab2)
        shutil.copy(secondaryslctab,secondaryslctab2)
        shutil.copy(secondaryrslctab,secondaryrslctab2)
        for iw in iws:
            os.system("sed -i '/{}/d' {}".format(iw,masterslctab2))
            os.system("sed -i '/{}/d' {}".format(iw,secondaryslctab2))
            os.system("sed -i '/{}/d' {}".format(iw,secondaryrslctab2))
            if secondary3tab:
                os.system("sed -i '/{}/d' {}".format(iw,secondary3tab2))
        masterslctab = masterslctab2
        secondaryslctab = secondaryslctab2
        secondaryrslctab = secondaryrslctab2
        if secondary3tab:
            secondary3tab = secondary3tab2
        print('not using hgt here')
        demhgt = '-'
    # S1_coreg_TOPS <SLC1_tab> <SLC1_ID> <SLC2_tab> <SLC2_ID> <RSLC2_tab> [hgt] [RLK] [AZLK] [poly1] [poly2] [cc_thresh] [fraction_thresh] [ph_stdev_thresh] [cleaning] [flag1] [RSLC3_tab] [RSLC3_ID]
    #cmd = 'S1_coreg_TOPS_noifg {} {} {} {} {} {} {} {} - - 0.8 0.01 0.8 0 1 {} {} > {} 2> {}'.format(masterslctab, masterdatestr, secondaryslctab, secondarydatestr, 
    #            secondaryrslctab, demhgt, str(gc.rglks), str(gc.azlks), secondary3tab, secondary3datestr, logfile, errfile)
    #
    #ML - gamma since version 20200728 - this really improved - we can coregister data we were not able to before!
    # usage: ScanSAR_coreg.py <SLC1_tab> <SLC1_ID> <SLC2_tab> <SLC2_ID> <RSLC2_tab> [hgt] [rlks] [azlks] [options]
    extracmd = ' '
    if secondary3datestr:
        extracmd = '--RSLC3_tab {0} --RSLC3_ID {1}'.format(secondary3tab, secondary3datestr)
    if skiphei:
        demhgt = '-'
    #cmd = 'ScanSAR_coreg.py {0} {1} {2} {3} {4} {5} {6} {7} --use_existing --no_int --no_cleaning --wdir {8} '.format(masterslctab, masterdatestr, secondaryslctab, secondarydatestr, secondaryrslctab, demhgt, str(gc.rglks), str(gc.azlks), procdir) + extracmd + ' > {0} 2> {1}'.format(logfile, errfile)
    # 2023/10: ML: tricking the coreg for iono effect in azimuth (pixel shift higher than can be captured by SD). no azi offset is applied to resample after ICC! coh will be a bit lower (azimuth-based) if orbits are not ok or if iono gradient is too strong
    # cmd = 'lics_ScanSAR_coreg.py {0} {1} {2} {3} {4} {5} {6} {7} --it1 2 --use_existing --no_int --wdir {8} '.format(masterslctab, masterdatestr, secondaryslctab, secondarydatestr, secondaryrslctab, demhgt, str(gc.rglks), str(gc.azlks), procdir) + extracmd + ' > {0} 2> {1}'.format(logfile, errfile)
    # 2026/11: ML: decreasing --it1 to 1 as speed matters
    # 2026/12: actually allowing it to be set via global_config...
    cmd = 'lics_ScanSAR_coreg.py {0} {1} {2} {3} {4} {5} {6} {7} --it1 {8} --it2 {9} --use_existing --no_int --wdir {10} '.format(
        masterslctab, masterdatestr, secondaryslctab, secondarydatestr, secondaryrslctab, demhgt, str(gc.rglks), str(gc.azlks), str(iter_icc), str(iter_sd),
        procdir) + extracmd + ' > {0} 2> {1}'.format(logfile, errfile)

    # DAZ COMMENT: daz db cc_azi values where abs>140 mm are not reliable - their shift is doubled due to my error in lics_ScanSAR_coreg
    # need to divide by 2; this affects cc_azi values between 2023/10 until 2024/06/21 (when this got fixed)

    print(cmd)
    print('WARNING, 2023/10: using existing rslc/mli of reference epoch. might be wrong for missing-bursts epochs - please report to earmla in case of error')
    # this (above) issue is related to --use_existing param)
    #now this may take some 80 minutes
    rc = os.system(cmd)
    # finally do the checks and move files where they belong
    gamma_qual = os.path.join(procdir, masterdatestr+'_'+secondarydatestr+'.coreg_quality')
    gamma_lut = os.path.join(procdir, secondarydatestr+'.mli.lt')
    gamma_off = os.path.join(procdir, masterdatestr+'_'+secondarydatestr+'.off')
    gamma_coreg_results = os.path.join(procdir, masterdatestr+'_'+secondarydatestr+'.results')
    pom = 1
    if os.path.exists(gamma_coreg_results):
        resfile = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'),masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d')+'.results')
        rc = shutil.copyfile(gamma_coreg_results, resfile)
    else:
        print('error - the results file does not exist: '+gamma_coreg_results)
        #pom = 1
    #else:
    #    pom = 0
    if os.path.exists(gamma_off):
        offfile = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'),masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d')+'.off')
        rc = shutil.copyfile(gamma_off,offfile)
        #pom = 1
    else:
        pom = 0
    if os.path.exists(gamma_lut):
        lutfile = os.path.join(procdir,'RSLC',secondarydate.strftime('%Y%m%d'),masterdate.strftime('%Y%m%d')+'_'+secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
        rc = shutil.copyfile(gamma_lut,lutfile)
        #pom = 1
    else:
        print('output lut file was not generated. this happens often when SD is wrongly estimated')
        pom = 0
    if not os.path.exists(gamma_qual):
        pom = 0
    if pom == 0:
        print('Error - some of the result files were not generated')
        return 3
    # fill the coreg_quality file:
    with open(qualityfile, "a") as myfile:
            rc = myfile.write(str(cmd)+'\n')
            rc = myfile.write("Improvement of coregistration offset using intensity cross-correlation:\n")
    #cmd = 'grep matching_iteration_ {} >> {}'.format(gamma_qual, qualityfile)
    cmd = 'grep -A3 "matching iteration" {} >> {}'.format(gamma_qual, qualityfile)
    rc = os.system(cmd)
    with open(qualityfile, "a") as myfile:
            rc = myfile.write("Iterative improvement of refinement offset azimuth overlap regions:\n")
    #cmd = 'grep az_ovr_iteration_ {} >> {}'.format(gamma_qual, qualityfile)
    cmd = 'grep "az_ovr iteration" {} >> {}'.format(gamma_qual, qualityfile)
    rc = os.system(cmd)
    total_daztmp = grep1('azimuth_offset_polynomial:',gamma_off)
    total_daz = float(total_daztmp.split()[1])
    #if this is 0, it means an error in ESD estimation and should be cancelled - but keeping it 'bad' for NRT..
    if (total_daz == 0):
        print('daz was estimated as 0.0 px - this means for GAMMA that it failed J')
        if eidp:
            print('keeping it now, for the responder')
        else:
            return 2
    with open(qualityfile, "a") as myfile:
            rc = myfile.write("Total azimuth offset (w.r.t. LUT): {} (daz in SLC pixel)\n".format(total_daz))
            rc = myfile.write("(if the last iteration led to |daz| < 0.0005 px then this iteration was ignored)\n")
    return 0

#########################################################################

def coreg_secondary(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq,
                job_id, maxdays_sd = 181, eidp = False, skipmissing = True, skiphei = gc.skiphei,
                skip_any_offset_estimations = False):
    """ Coregister and resample secondary to master geometry
    masterdate is of type dt.datetime.date...
    """
    if skip_any_offset_estimations:
        print('skipping coreg in coreg_sec')
        iter_icc = 0
        iter_sd = 0
    else:
        iter_icc = gc.iter_icc
        iter_sd = gc.iter_sd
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
    procsecondarylist = get_nomissing_rslcs(rslcdir, masterdate, procsecondarylist)
    if not procsecondarylist.empty:
        procsecondarylist = procsecondarylist.values.transpose().tolist()[0]
    else:
        procsecondarylist = []
    print("Found existing RSLCs with probably no missing bursts: ... {0}".format(procsecondarylist))
    procsecondarydiff = [dt.datetime.strptime(s,'%Y%m%d')-secondarydate for s in
                                                                    procsecondarylist]
    # print "proc secondary diffs {0}".format(procsecondarydiff)
    #get secondary bursts
    secondarybursts = lq.get_frame_bursts_on_date(framename,secondarydate)
    #get master bursts - should be same as for frame!
    masterbursts = lq.get_bursts_in_frame(framename)
    #try:
    #    masterbursts = lq.get_frame_bursts_on_date(framename,masterdate)
    #except:
    #    print('warning, cannot get list of master bursts. assuming same bursts as the secondary img..')
    #    masterbursts = secondarybursts
    #    #i may do some more check here... like in arc_licsar.sh
############################################################ Find nearest (date) coregestered secondary (already processed secondary) to use as auxiliary
    rslc3override = ''
    cond = True
    while cond: #sweep through processed secondarys till an appropriate aux is found, or till no processed secondary available
        if procsecondarydiff: # other secondarys have been processed
            if np.min(np.abs(procsecondarydiff)) < masterdiff and np.min(
                    np.abs(procsecondarydiff)) > dt.timedelta(0): 
                # secondarys closer than master
                secondary3ix = np.argsort(np.abs(procsecondarydiff))[0]
                secondary3date = dt.datetime.strptime(procsecondarylist[secondary3ix],'%Y%m%d')
                print("found potential aux secondary date {0}".format(secondary3date))
                if rslc3override == '':
                    rslc3override = secondary3date
                secondary3rslcdir = os.path.join(rslcdir,secondary3date.strftime('%Y%m%d'))
                #print(secondarybursts)
                #print(masterbursts)
                try:
                    secondary3bursts = lq.get_frame_bursts_on_date(framename,secondary3date)
                except:
                    #happens in EIDP when the -z filelist doesn't include the RSLC3
                    secondary3bursts = ''
                if len(secondary3bursts) == 0:
                    print('warning, cannot get list of RSLC3 bursts. assuming same bursts as master..')
                    print('THIS ACTUALLY IS CONSIDERED A BUG, SO CAREFUL!')
                    secondary3bursts = masterbursts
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
                    if not skipmissing:
                        print("not valid as aux secondary")
                        if len(procsecondarylist)>1:
                            procsecondarylist.pop(secondary3ix)
                            procsecondarydiff.pop(secondary3ix)
                        else:
                            cond = False
                            print("but it is the last available - trying to keep this one, see what happens (inform Milan if it fails)")
                    else:
                        print('the RSLC3 candidate has missing bursts reported but we now keep them (skipmissing=True)')
                        cond = False # use the RSLC3 anyway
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
    #check to limit max btemp
    if not secondary3date:
        tocheck = masterdate
    else:
        tocheck = secondary3date.date()
    if abs(tocheck-secondarydate.date()).days > maxdays_sd:
        print('time difference between RSLCs exceed max Btemp allowed for SD estimation = '+str(maxdays_sd)+' days')
        if not eidp:
            print('skipping')
            os.remove(secondaryLockFile)
            return 1
        else:
            if not rslc3override == '':
                print('trying to override the bursts check - but expect problems..')
                secondary3date = rslc3override
    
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
    print('WARNING, we will now not generate master tab file - it may contain wrong path..')
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+'_tab')
    masterfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.rslc')
    if not os.path.exists(masterslctab):
        rc, msg = make_SLC_tab(masterslctab,masterfilename,swathlist)
        if rc > 0:
            print('Something went wrong creating the master tab file...')
            return 1
    #secondary slc tab file
    secondaryslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'_tab')
    secondaryfilename = os.path.join(secondaryslcdir,secondarydate.strftime('%Y%m%d')+'.slc')
    if not os.path.exists(secondaryslctab):
        rc, msg = make_SLC_tab(secondaryslctab,secondaryfilename,swathlist)
        if rc > 0:
            print('Something went wrong creating the secondary tab file...')
            return 1
    #resampled secondary slc tab file
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    secondaryrfilename = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.rslc')
    #if not os.path.exists(secondaryrslctab):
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
    with open(qualityfile, "w") as myfile:
        rc = myfile.write('Coregistration quality of SLC dated '+secondarydate.strftime('%Y%m%d')+"\n")
    if secondary3date:
        with open(qualityfile, "a") as myfile:
            rc = myfile.write("Spectral diversity estimation will be performed through near RSLC: "+secondary3date.strftime('%Y%m%d')+"\n")
    #print('WARNING - some issues detected with wrong detection of missing bursts')
    #print('doing workaround here - ALWAYS check the burst correspondence through GAMMA command')
    #print('this needs to be improved - I recommend full rewrite of coreg_lib.py -- really, better do it from scratch as this contains routines from year 0..er.. 2015')
    #if not missingbursts:
    #    missingbursts = ['fakemissingburst']
    #if not missingbursts:
    if 1==1:        #print('All bursts available, no recropping of master necessary...')
        print('debug place 1')
        #coreg_secondary_common(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id)
        rc = coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3tab,qualityfile, eidp = eidp, skiphei = skiphei, iter_icc = iter_icc, iter_sd = iter_sd)
        if rc != 0:
            print("\nError:", file=sys.stderr)
            print("Something went wrong during coregistration", file=sys.stderr)
            if os.path.exists(secondaryrslcdir):
                shutil.rmtree(secondaryrslcdir)
            return rc
        #Do the RSLC mosaic (should actually exist from the previous steps..
        if not os.path.exists(secondaryrfilename):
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
                
    else:
############################################################ Crop master to fit with smaller secondary
        # this solution was working also with the 20181130 gamma codes. Keeping as it is..
        #print('There are '+str(len(missingbursts))+' missing bursts at either or both ends of the scene')
        #print('..recropping master file')
        #if secondary3date:
        #    print('..and also recropping auxilliary secondary')
        #with open(qualityfile, "a") as myfile:
        #    rc = myfile.write("There were missing bursts. Related coreg routine was used \n")
        masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')
                                                                            +'_tab')
        masterslcfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                            +'.rslc')
        croptext = '_crop_'+secondarydate.strftime('%Y%m%d')
        croptab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+croptext+
                                                                        '_tab')
        cropfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')
                                                                        +croptext+'.rslc')
        croptext = '_crop_'+secondarydate.strftime('%Y%m%d')
        secondary_croptab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+croptext+
                                                                        '_tab')
        secondary_cropfilename = os.path.join(secondaryrslcdir,
                                secondarydate.strftime('%Y%m%d')+croptext+'.rslc')
        # prepare tab:
        rc, msg = make_SLC_tab(secondary_croptab,secondary_cropfilename,swathlist)
        if not os.path.exists(secondaryrslcdir):
            os.mkdir(secondaryrslcdir)
        #print('..rebuilding secondary file')
        # if the master TOPS_par is too old, need to regenerate it!
        #if .........:
        #     par_S1_SLC........
        # S1_coreg_TOPS_burst_selection <SLC1_tab> <SLC2_tab> <SLC2_tab1> [mode]
        #try new version:
        cmd = 'S1_coreg_TOPS_burst_selection {} {} {} 0 >/dev/null 2>/dev/null'.format(masterslctab, secondaryslctab, secondary_croptab)
        print('bursts selection based on GAMMA (may not work for old primary SLCs)')
        print(cmd)
        rc = os.system(cmd)
        if os.listdir(secondaryrslcdir):
            #so this went ok... now let's just use it for processing
            rc = coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryrslcdir,secondaryrslcdir,secondary_croptab,secondaryrfilename,secondary3tab,qualityfile, eidp=eidp, skiphei = skiphei)
            if rc != 0:
                print("\nError:", file=sys.stderr)
                print("Something went wrong during coregistration", file=sys.stderr)
                if os.path.exists(secondaryrslcdir):
                    shutil.rmtree(secondaryrslcdir)
                return rc
            #Do the RSLC mosaic (should actually exist from the previous steps..
            if not os.path.exists(secondaryrfilename):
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
        else:
            #this often means that the master file was initialised using old version of GAMMA
            #loop through swaths
            print('(cropping on swath level)')
            for iw in swathlist: #['IW1','IW2','IW3']:
            #get master and secondary bursts
                iwthisburst_m = sorted([b[0] for b in masterbursts if iw in b[0]])
                iwthisburst_s = sorted([b[0] for b in secondarybursts if iw in b[0]])
            #find indices which match secondary bursts
                iwstart = iwthisburst_m.index(iwthisburst_s[0])+1
                iwstop = iwthisburst_m.index(iwthisburst_s[-1])+1
            #Create master slc tab file
                mastertabiw = masterslctab+'.'+iw
                rc, msg = make_SLC_tab(mastertabiw,masterslcfilename,[iw])
                if rc > 0:
                    print('Something went wrong creating the master tab file...')
                    return 1
            #create a corresponding cropped master slc tab file
                croptabiw = croptab+'.'+iw
                rc, msg = make_SLC_tab(croptabiw,cropfilename,[iw])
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
                if SLC_copy_S1_TOPS(mastertabiw,croptabiw, bursttab,'',procdir,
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
                    secondary3slctabiw = secondary3slctab+'.'+iw
                    rc, msg = make_SLC_tab(secondary3slctabiw,secondary3slcfilename,[iw])
                    if rc > 0:
                        print('Something went wrong creating the auxiliary secondary tab file...')
                        return 1
                #create a corresponding crop tab file for aux secondary
                    secondary3_croptab = os.path.join(procdir,'tab',
                                    secondary3date.strftime('%Y%m%d')+croptext+'_tab')
                    secondary3_cropfilename = os.path.join(secondary3rslcdir,
                                    secondary3date.strftime('%Y%m%d')+croptext+'.rslc')
                    secondary3_croptabiw = secondary3_croptab+'.'+iw
                    rc, msg = make_SLC_tab(secondary3_croptabiw,secondary3_cropfilename,[iw])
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
            #       if SLC_copy_S1_TOPS(masterslctab,secondary3_croptaw,.......
            #oh no, it was an error -- took too long to find it out..
                    if SLC_copy_S1_TOPS(secondary3slctabiw,secondary3_croptabiw,
                                       bursttab,'',procdir,logfilename):
                        print("\nError:", file=sys.stderr)
                        print("Something went wrong recropping the master SLC", file=sys.stderr)
                        return 5
            #mosaic cropped files
            logfilename = os.path.join(procdir,'log','SLC_mosaic_S1_TOPS_'+
                                       masterdate.strftime('%Y%m%d')+
                                       '_{0}'+croptext+'.log'.format(iw))
            rc, msg = make_SLC_tab(croptab,cropfilename,swathlist)
            print('(mosaicking cropped swaths)')
    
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
                                'multilookRSLC_'+masterdate.strftime('%Y%m%d')+croptext+'.log')
            print('(multilooking cropped mosaic)')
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
            print('(cropping DEM, geocoding,..)')
            rc = geocode_dem(masterrslcdir,geocropdir,demdir,
                    procdir,masterdate.strftime('%Y%m%d')+croptext,gc.outres)
        #finally the coregistration itself
            rc = coreg_secondary_common(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryslctab,secondaryrfilename,secondary3_croptab,qualityfile,True, eidp = eidp, skiphei = skiphei)
            if rc != 0:
                print("\nError:", file=sys.stderr)
                print("Something went wrong during coregistration", file=sys.stderr)
                if os.path.exists(secondaryrslcdir):
                    shutil.rmtree(secondaryrslcdir)
                return rc
        # as final touches, rslcs for all swaths separately will be padded. therefore there will be no issues mosaicking in the future
            for iw in swathlist: #['IW1','IW2','IW3']:
                if os.path.exists(os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.'+iw+'.rslc')):
                    masterOrigRslc = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.'+iw+'.rslc')
                    masterCropRslc = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+croptext+'.'+iw +'.rslc')
                    if os.path.getsize(masterOrigRslc) != os.path.getsize(masterCropRslc):
                        # do the padding here... this seems like the easier solution on the 'ghosting' problem
                        # better (disk saving) option would be to save just azimuth offset (lines) towards orig. master
                        # and use it for generating RSLC mosaic. however this would need more coding and...
                        # we are not going to store the full RSLCs anyway....
                        # also, padding the IW RSLCs would be more savvy towards RAM memory needs
                        azoffsetcall = ['master2mastercrop_offset.sh',
                                        os.path.join(masterrslcdir,
                                                     masterdate.strftime('%Y%m%d')+'.'+iw),
                                        'rslc',
                                        os.path.join(masterrslcdir,
                                                     masterdate.strftime('%Y%m%d'))+croptext+'.'+iw,
                                        'rslc']
                        azoffset = subp.check_output(azoffsetcall).strip()
                        azoffset = azoffset.decode('ascii')
                        rslccall = ['rslc2rslc.sh',
                                    os.path.join(masterrslcdir,
                                                     masterdate.strftime('%Y%m%d')+'.'+iw),
                                    os.path.join(secondaryrslcdir,
                                                     secondarydate.strftime('%Y%m%d')+'.'+iw),
                                    str(azoffset)]
                        rc = subp.check_call(rslccall)
                        if rc > 0:
                            print("\nError:", file=sys.stderr)
                            print("Something went wrong zero padding cropped RSLC.", file=sys.stderr)
                            return 4
            #Do the RSLC mosaic
            rc, msg = make_SLC_tab(masterslctab,masterslcfilename,swathlist)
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
    ####
    ############################################################ Pad cropped data
    #### this part is to save the azimuth offset (lines no.) between orig and cropped master. it may be useful for the LUT-only recoregistration
            #print('Padding coregistered data to the original master extent')
            azoffsetcall = ['master2mastercrop_offset.sh',
                            os.path.join(masterrslcdir,
                                         masterdate.strftime('%Y%m%d')),
                            'rslc',
                            os.path.join(masterrslcdir,
                                         masterdate.strftime('%Y%m%d'))+croptext,
                            'rslc']
            azoffset = subp.check_output(azoffsetcall).strip()
            azoffset = azoffset.decode('ascii')
            with open(qualityfile, "a") as myfile:
                myfile.write("There were missing bursts. The azimuth offset towards master SLC is: \n")
                myfile.write("azoffset_lines: "+str(azoffset)+"\n")
# this is residual from previous version where missing bursts were mosaicked and only then padded (here we would need to keep mosaic instead of IWs)
        #rslccall = ['rslc2rslc.sh',
        #            os.path.join(masterrslcdir,
        #                             masterdate.strftime('%Y%m%d')),
        #            os.path.join(secondaryrslcdir,
        #                             secondarydate.strftime('%Y%m%d')),
        #            str(azoffset)]
        #rc = subp.check_call(rslccall)
        #if rc > 0:
        #    print("\nError:", file=sys.stderr)
        #    print("Something went wrong zero padding cropped RSLC.", file=sys.stderr)
        #    return 4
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
    tables (and off files) are stored. keeping same parameters as the old version, for compatibility
    We expect lookup table to be in LUT/secondaryDATE/MASTER_secondaryDATE.slc.mli.lt (and off file should exist)
    Note the lt is after both rdc_trans+ICC coregistration, and the ESD estimate is inside the off file (in the same LUT/DATE directory)
    """
    print('\nRecoregistering epoch {0}...'.format(secondarydate.date()))
    
    #get/create secondary slc directory paths
    secondaryslcdir = os.path.join(slcdir,secondarydate.strftime('%Y%m%d'))
    secondaryrslcdir = os.path.join(rslcdir,secondarydate.strftime('%Y%m%d'))
    secondarylutdir = os.path.join(rslcdir,'../LUT',secondarydate.strftime('%Y%m%d'))
    if not os.path.exists(secondaryrslcdir):
        os.mkdir(secondaryrslcdir)
        #return 6 # secondary rslc dir doesn't exist!!

    #Create lock file for coregistration
    secondaryLockFile = secondaryrslcdir+secondarydate.strftime('/%Y%m%d.lock')
    open(secondaryLockFile,'a').close() # OSX doesn't like os.mknod

    #master slc paths
    masterslcdir = os.path.join(slcdir,masterdate.strftime('%Y%m%d'))
    masterrslcdir = os.path.join(rslcdir,masterdate.strftime('%Y%m%d'))

    #this part may be needed to update! (?)
    #get secondary bursts
    secondarybursts = lq.get_frame_bursts_on_date(framename,secondarydate)
    #get master bursts
    masterbursts = lq.get_frame_bursts_on_date(framename,masterdate)
    if not masterbursts:
        masterbursts = lq.get_bursts_in_frame(framename)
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

    #pair = os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'_'+
    #                       secondarydate.strftime('%Y%m%d'))
    #offset parameter file path - should be the final one
    #offfile = pair+'.off'
    #refine2file = offfile+'.refine2'
    #refine2file = offfile
############################################################ Geomatric coregistration
    #if no missing bursts....
    #missingbursts = False
    if not missingbursts:
        #print('debug place 2')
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
        lut = os.path.join(secondarylutdir,
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
        offfile = os.path.join(secondarylutdir, masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.off')
        if not os.path.exists(lut):
            lut =  os.path.join(secondaryrslcdir,
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
            offfile = os.path.join(secondaryrslcdir, masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.off')
            if not os.path.exists(lut):
                return 7 # Couldn't find previous look up table
        
        if not os.path.exists(offfile):
            licsar_procdir = os.environ['LiCSAR_procdir']
            track = str(int(framename[:3]))
            coreg_qual_old = os.path.join(licsar_procdir,track,framename,'log/coreg_quality_'+masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.log')
            if os.path.exists(coreg_qual_old):
                rc = regenerate_offfile(offfile, coreg_qual_old, mastermlipar)
            else:
                print('RSLC cannot be regenerated since neither off nor coreg_qual log file exists')
                return 7
            if not os.path.exists(offfile):
                return 7
        logfile = os.path.join(procdir,'log','SLC_interp_lt_'+
                               masterdate.strftime('%Y%m%d')+'_'+
                               secondarydate.strftime('%Y%m%d')+'.log')

        print('Resampling the SLC using the existing LUT')
        if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,masterslctab,
                                     masterpar,lut,mastermlipar,secondarymlipar,
                                     offfile,secondaryrslctab,secondaryrfilename,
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
        offfile = os.path.join(secondaryrslcdir, masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.off')
        if not os.path.exists(lut):
            lut = os.path.join(secondarylutdir,
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
            offfile = os.path.join(secondarylutdir, masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.off')
            if not os.path.exists(lut):
                return 7 # Couldn't find previous look up table
        ww=int(grep1('interferogram_width', offfile).split(':')[1].strip())
        ll=int(grep1('interferogram_azimuth_lines', offfile).split(':')[1].strip())
        dimensions_lut = ww*ll
        ww=int(grep1('range_samples', secondarymlipar).split(':')[1].strip())
        ll=int(grep1('azimuth_lines', secondarymlipar).split(':')[1].strip())
        dimensions_secondarymli = ww*ll
        if not (dimensions_lut == dimensions_secondarymli):
            print('This SLC has missing bursts not corresponding to the LUT (it was perhaps created from the full). Trying the full coreg here but better re-download the epoch data..')
            return coreg_secondary(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id = -1, maxdays_sd = 181, eidp = False)
############################################################ Crop master to fit with smaller secondary
        print('Missing bursts at either or both ends of the scene, recropping '\
                'master, and auxiliary secondary if necessary...')
    #loop through swaths
        for iw in ['IW1','IW2','IW3']:
        #get master and secondary bursts
            iwthisburst_m = sorted([b[0] for b in masterbursts if iw in b[0]])
            iwthisburst_s = sorted([b[0] for b in secondarybursts if iw in b[0]])
        #find indices which match secondary bursts
            i=0
            iwstart=False
            iwstop=False
            # Note: the '+1' here is because then we will extract bursts from GAMMA par files that number bursts starting from 1
            while i<len(iwthisburst_s):
                try:
                    iwstart = iwthisburst_m.index(iwthisburst_s[i])+1 
                    break
                except:
                    i=i+1
            i=0
            while i<len(iwthisburst_s):
                try:
                    iwstop = iwthisburst_m.index(iwthisburst_s[int(-1*(i+1))])+1
                    break
                except:
                    i=i+1
            if (not iwstart) or (not iwstop):
                print('common bursts not found, cannot recoregister - jumping to common coreg (or should we return error here?)')
                return coreg_secondary(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id = -1, maxdays_sd = 181, eidp = False)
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

    #mosaic cropped file (does this mean if aux secondary is present we only use that cropped file?)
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
        logfile = os.path.join(procdir,'log','rdc_trans_'+
                               masterdate.strftime('%Y%m%d')+'_'+
                               secondarydate.strftime('%Y%m%d')+'.log')
        print('Resampling cropped SLC using the existing LUT')
        if not SLC_interp_lt_S1_TOPS(secondaryslctab,secondarypar,croptab,
                                     cropfilename+'.par',lut,mastermlipar,
                                     secondarymlipar,
                                     offfile,secondaryrslctab,secondaryrfilename,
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

def regenerate_offfile(offfile, coreg_qual, mastermlipar):
    if os.path.exists(offfile):
        print('the off file already exists, stopping regeneration')
        return 1
    print('Regenerating off file from existing coreg_qual')
    rangepixels = grep1('range_samples:',mastermlipar.replace('slc.mli.par','slc.par')).split(':')[1].strip()
    width = grep1('range_samples:',mastermlipar).split(':')[1].strip()
    length = grep1('azimuth_lines:',mastermlipar).split(':')[1].strip()
    try:
        total_az_wrt_rdc = grep1('Total azimuth offset',coreg_qual).split(':')[1].strip().split()[0]
    except:
        print('Total azimuth offset not estimated in '+coreg_qual+'. Cancelling recoreg')
        return 1
    az_crosscorronly = grep1('intensity_matching:',coreg_qual).split(':')[1].strip().split()[0]
    azoff = float(total_az_wrt_rdc) - float(az_crosscorronly)
    
    with open(offfile, 'w') as f:
        f.write('Gamma Interferometric SAR Processor (ISP)\n')
        f.write('Interferogram and Image Offset Parameter File\n')
        f.write('initial_range_offset:                    0\n')
        f.write('initial_azimuth_offset:                  0\n')
        f.write('slc1_starting_range_pixel:               0\n')
        f.write('number_of_slc_range_pixels:          {0}\n'.format(rangepixels))
        f.write('offset_estimation_starting_range:        0\n')
        f.write('offset_estimation_ending_range:          0\n')
        f.write('offset_estimation_range_samples:        32\n')
        f.write('offset_estimation_range_spacing:         0\n')
        f.write('offset_estimation_starting_azimuth:      0\n')
        f.write('offset_estimation_ending_azimuth:        0\n')
        f.write('offset_estimation_azimuth_samples:      64\n')
        f.write('offset_estimation_azimuth_spacing:       0\n')
        f.write('offset_estimation_window_width:         64\n')
        f.write('offset_estimation_window_height:        64\n')
        f.write('offset_estimation_threshold:          0.10\n')
        f.write('range_offset_polynomial:         0.00000   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00\n')
        f.write('azimuth_offset_polynomial:    {0} 0.0000e+00 0.0000e+00 0.0000e+00 0.0000e+00 0.0000e+00\n'.format(str(azoff)))
        f.write('slc1_starting_azimuth_line:               0\n')
        f.write('interferogram_azimuth_lines:           {0}\n'.format(length))
        f.write('interferogram_width:                   {0}\n'.format(width))
        f.write('first_nonzero_range_pixel:                0\n')
        f.write('number_of_nonzero_range_pixels:        {0}\n'.format(width))
        f.write('interferogram_range_looks:               20\n')
        f.write('interferogram_azimuth_looks:              4\n')
        f.write('interferogram_range_pixel_spacing:      46.591240   m\n')
        f.write('interferogram_azimuth_pixel_spacing:    55.839120   m\n')
        f.write('resampled_range_pixel_spacing:           0.000000   m\n')
        f.write('resampled_azimuth_pixel_spacing:         0.000000   m\n')
        f.write('resampled_starting_ground_range:         0.00000   m\n')
        f.write('resampled_pixels_per_line:               0\n')
        f.write('resampled_number_of_lines:               0\n\n')
    return 0


def recoreg_secondary_old(secondarydate,slcdir,rslcdir,masterdate,framename,procdir,lq):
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
        print('debug place 3')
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
                os.remove(secondaryLockFile)
                return 2
            logfilename = os.path.join(procdir,'log','SLC_copy_S1_TOPS_'+
                                       masterdate.strftime('%Y%m%d')+
                                       '_crop.log')
        #copy out bursts which are relevant to the cropped master
            if SLC_copy_S1_TOPS(masterslctab,croptab,bursttab,'',procdir,
                                                                    logfilename):
                print("\nError:", file=sys.stderr)
                print("Something went wrong recropping the master SLC", file=sys.stderr)
                os.remove(secondaryLockFile)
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
            os.remove(secondaryLockFile)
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
            os.remove(secondaryLockFile)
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
            os.remove(secondaryLockFile)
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
            os.remove(secondaryLockFile)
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




################################################################################
# Co-register secondary function for stripmaps
# (by Daniel Juncu, Uni of Leeds)
# currently co-registration follows ISP_users_guide A.3, p.47 ff
# alternative approach could be implemented from GEO_users_guide Section I, p.81 ff
################################################################################
def coreg_secondary_common_sm(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryrfilename,qualityfile,crop = False):
    if not crop:
        croptext=''
        geodir = os.path.join(procdir,'geo')
    else:
        croptext='_crop_'+secondarydate.strftime('%Y%m%d')
        geodir = os.path.join(secondaryrslcdir,'geo')
    mastermli = os.path.join(procdir,'SLC',masterdate.strftime('%Y%m%d'),
                             masterdate.strftime('%Y%m%d')+croptext+'.slc.mli')
    #master mli param file path
    masterslctab = os.path.join(procdir,'tab',masterdate.strftime('%Y%m%d')+croptext+'_tab')
    mastermlipar = os.path.join(procdir,'SLC',masterdate.strftime('%Y%m%d'),
                             masterdate.strftime('%Y%m%d')+croptext+'.slc.mli.par')
    [mliwidth,mlilength]=get_mli_size(mastermlipar)
    #master param file path
    masterpar = os.path.join(masterrslcdir,
                             masterdate.strftime('%Y%m%d')+croptext+'.rslc.par')
    masterslcfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+croptext+'.rslc')
    secondaryslcfilename    = os.path.join(secondaryslcdir,secondarydate.strftime('%Y%m%d')+croptext+'.slc')
    #secondary mli param file path
    secondaryRmlipar = os.path.join(secondaryrslcdir,
                            secondarydate.strftime('%Y%m%d')+'.rslc.mli.par')
    secondaryRmlifile = os.path.join(secondaryrslcdir,
                            secondarydate.strftime('%Y%m%d')+'.rslc.mli')
    #master param file path
    secondarypar = os.path.join(secondaryslcdir,
                            secondarydate.strftime('%Y%m%d')+'.slc.par')
    secondaryRpar = os.path.join(secondaryrslcdir,
                            secondarydate.strftime('%Y%m%d')+'.rslc.par')
    secondaryrslctab = os.path.join(procdir,'tab',secondarydate.strftime('%Y%m%d')+'R_tab')
    #DEM height file
    demhgt = os.path.join(geodir,masterdate.strftime('%Y%m%d')+croptext+'.hgt')
    #lookup table path
    lut = os.path.join(secondaryrslcdir,
                       masterdate.strftime('%Y%m%d')+'_'+
                       secondarydate.strftime('%Y%m%d')+'.slc.mli.lt')
    pair = os.path.join(secondaryrslcdir,masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d'))
    #offset parameter file path
    offfile = pair+'.off'
    dofffile = pair+'.doff'
    #setting logfile and going on
    logfile_offset = os.path.join(procdir,'log','create_offset_'+
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.log')
    if not create_offset(masterpar,secondarypar,offfile,str(1),
                         str(1),logfile_offset):
        print("\nError:", file=sys.stderr)
        print("Something went wrong creating the offset file.", file=sys.stderr)
        return 4
    with open(qualityfile, "a") as myfile:
            myfile.write("Improvement of coregistration offset using intensity cross-correlation:\n")
    print("Offset estimation using intensity cross-correlation")
    shutil.copyfile(offfile,offfile+'.start')
    print("Offset estimation using using orbit information")
    # estimation of offset using orbit information
    if not init_offset_orbit(masterpar,secondarypar,offfile,logfile_offset):
        print("\nError:", file=sys.stderr)
        print("Something went wrong estimating offset using orbit information (1).", file=sys.stderr)
        return 4
    print("Improve offset estimate")
    # improve estimate (multi-looked)
    #previously: gc.rglks, gc. azlks
    ##if not init_offset(masterslcfilename,secondaryslcfilename,masterpar,secondarypar,offfile, 4, 4, logfile_offset, 512, 512, 0.15, False):
    ##    print("\nError:", file=sys.stderr)
    ##    print("Something went wrong estimating offset using orbit information (2).", file=sys.stderr)
    ##    return 4
    ### improve estimate (single-look)
    ##if not init_offset(masterslcfilename,secondaryslcfilename,masterpar,secondarypar,offfile, 1, 1, logfile_offset, 128, 128, 0.15, False):
    ##    print("\nError:", file=sys.stderr)
    ##    print("Something went wrong estimating offset using orbit information (3).", file=sys.stderr)
    ##    return 4
    logfile = os.path.join(procdir,'log','offset_pwr_'+
                       masterdate.strftime('%Y%m%d')+'_'+
                       secondarydate.strftime('%Y%m%d')+'.log')
    if not offset_pwr(masterslcfilename,secondaryslcfilename,masterpar,secondarypar,offfile,pair,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong with offset estimation.", file=sys.stderr)
        return 4
    #then we do offset fitting (gamma recommends offset_fit and not offset_fitm)
    if not offset_fit(pair,offfile,pair+'.off.out',acqMode='sm'):
        print("\nError:", file=sys.stderr)
        print("Something went wrong with offset fitting.", file=sys.stderr)
        return 4
    fittmp = grep1('final model fit std. dev.',pair+'.off.out')
    range_stdev = float(fittmp.split(':')[1].split()[0])
    azimuth_stdev = float(fittmp.split(':')[2])
    daztmp = grep1('azimuth_offset_polynomial:',offfile)
    drtmp = grep1('range_offset_polynomial:',offfile)
    daz = float(daztmp.split()[1])
    daz_mli = daz/gc.azlks
    dr = float(drtmp.split()[1])
    dr_mli = dr/gc.rglks
    if os.path.exists(pair+'.diff_par'): os.remove(pair+'.diff_par')
    logfile = os.path.join(procdir,'log',
                   'resampling_'+
                   masterdate.strftime('%Y%m%d')+'_'+
                   secondarydate.strftime('%Y%m%d')+'.log')
    # resample 
    print("Resampling...")
    if not SLC_interp(secondaryslcfilename, masterpar, secondarypar, offfile, secondaryrfilename, secondaryRpar,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong resampling the secondary SLC", file=sys.stderr)
        return 3
    # multi look RSLC
    logfile = os.path.join(procdir,'log',
                   'multilooking'+
                   masterdate.strftime('%Y%m%d')+'_'+
                   secondarydate.strftime('%Y%m%d')+'.log')
    print("multi look RSLC...")    
    if not multi_look(secondaryrfilename, secondaryRpar, secondaryRmlifile, secondaryRmlipar, gc.rglks, gc.azlks, logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong multilooking", file=sys.stderr)
        return 3
    logfile = os.path.join(procdir,'log','rdc_trans_'+
                           masterdate.strftime('%Y%m%d')+'_'+
                           secondarydate.strftime('%Y%m%d')+'.log')
    # create lookup table from master and secondary mli par and master height file
    print('Derive lookup table for MLI coregistration...')
    if not rdc_trans(mastermlipar,demhgt,secondaryRmlipar,lut,logfile):
        print("\nError:", file=sys.stderr)
        print("Something went wrong during lookup table generation.", file=sys.stderr)
        return 2    
    return 0
#########################################################################

#########################################################################
# coreg secondary to master for stripmaps
####
def coreg_secondary_sm(secondarydate,slcdir,rslcdir,masterdate,framename,procdir, lq, job_id):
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
############################################################ Create input tab files
    masterfilename = os.path.join(masterrslcdir,masterdate.strftime('%Y%m%d')+'.rslc')
    secondaryfilename = os.path.join(secondaryslcdir,secondarydate.strftime('%Y%m%d')+'.slc')
    secondaryrfilename = os.path.join(secondaryrslcdir,secondarydate.strftime('%Y%m%d')+'.rslc')
############################################################ Geometric coregistration
    qualityfile=os.path.join(procdir,'log','coreg_quality_'+
                              masterdate.strftime('%Y%m%d')+'_'+
                              secondarydate.strftime('%Y%m%d')+'.log')
    rc = coreg_secondary_common_sm(procdir,masterdate,masterrslcdir,secondarydate,secondaryslcdir,secondaryrslcdir,secondaryrfilename,qualityfile)
    if rc != 0:
        print("\nError:", file=sys.stderr)
        print("Something went wrong during coregistration", file=sys.stderr)
        return rc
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
