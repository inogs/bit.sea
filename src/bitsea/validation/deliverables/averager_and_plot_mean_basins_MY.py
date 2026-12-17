import argparse
from bitsea.utilities.argparse_types import date_from_str
from bitsea.utilities.argparse_types import existing_dir_path, existing_file_path
def argument():
    parser = argparse.ArgumentParser(description = '''
    Generates png maps, based on matplotlib.imshow(), of time averaged fields
    and bias and RMSD table with respect the datasets: CAFE and OCTAC
    
    Brief description of the algorithm:
    INPUTS                                               OPERATOR              OUTPUT
    (InputDir, varname, StartTime, EndTime)  ---->     time average       ---> 3D field
    (3d_field, Layer list )                  ----> vertical mean/integral ---> 2d map
    
    
    Example of output files:
    - ppn_2022_2024_comparisons.png
    - ppn_mean_basin_2021.txt
    
    Caveats:
    A unit conversion is performed.
    ''',
    formatter_class=argparse.RawTextHelpFormatter
    )

    parser.add_argument(   '--outdir', '-o',
                            type = existing_dir_path,
                            required =True,
                            help = ''' Output dir'''
                            )

    parser.add_argument(   '--inputdir', '-i',
                            type = existing_dir_path,
                            required = True,
                            help = 'Input dir')

    parser.add_argument(   '--varname', '-v',
                                type = str,
                                required = True,
                                default = '',
                                choices = ['ppn','P_c','P_z'] )
    parser.add_argument(   '--plotlistfile', '-l',
                                type = str,
                                required = True,
                                help = '''Plotlist_bio.xml"
                                ''')
    parser.add_argument(   '--maskfile', '-m',
                                type = existing_file_path,
                                required = True,
                                help = 'Path of the mask file')
    parser.add_argument(   '--optype', '-t',
                                type = str,
                                required = True,
                                default = '',
                                choices = ['integral','mean'],
                                help ="  INTEGRALE:  * heigth of the layer, MEDIA    :  average of layer")
    parser.add_argument(   '--starttime','-s',
                                type = date_from_str,
                                required = True,
                                help = 'start date in yyyymmdd format; just year 2021, 2022 or 2023 can be selected)')
    parser.add_argument(   '--endtime','-e',
                                type = date_from_str,
                                required = True,
                                help = 'start date in yyyymmdd format')      

    return parser.parse_args()
args = argument()

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from bitsea.commons.time_interval import TimeInterval
from bitsea.commons.Timelist import TimeList
from bitsea.commons.mask import Mask
from bitsea.commons.layer import Layer
from bitsea.layer_integral.mapbuilder import MapBuilder, Plot
from bitsea.commons.dataextractor import DataExtractor
from bitsea.commons.time_averagers import TimeAverager3D
from bitsea.layer_integral import coastline
import bitsea.commons.timerequestors as requestors
from pathlib import Path
from bitsea.commons.xml_module import get_subelements, get_node_attr
from xml.dom import minidom
from bitsea.commons import netcdf3
from bitsea.validation.deliverables.parula import parula_map as parula
from bitsea.validation.deliverables.batlow import batlow_map as batlow

from bitsea.basins import V2 as OGS 
from bitsea.commons.submask import SubMask
from bitsea.commons.utils import writetable

xmldoc = minidom.parse(args.plotlistfile)


INPUTDIR  = args.inputdir
OUTPUTDIR = args.outdir
var       = args.varname
DIR_OBS=Path("/g100_work/OGS_test2528/Observations/TIME_RAW_DATA/STATIC/Cafe_Octac/")


if  args.optype=='integral':
    maptype="Int"
else:
    maptype="Ave"

for lm in xmldoc.getElementsByTagName("LayersMaps"):
    for pdef in get_subelements(lm, "plots"):
        filevar = get_node_attr(pdef, "var")        
        if not filevar == var : continue
        PLOT = Plot(get_node_attr(pdef, "var"), get_node_attr(pdef, "longname"), get_node_attr(pdef, "plotunits"), [], [0,1] )
        for d in get_subelements(pdef, "depth"):
            levplot  = float(get_node_attr(d, "levplot")) 
            clim     = eval(get_node_attr(d, "clim"))
            L = Layer(get_node_attr(d,"top"), get_node_attr(d, "bottom"))
            PLOT.append_layer(L,clim=clim, mapdepthfilter=levplot)
            




clon,clat = coastline.get()
TheMask = Mask.from_file(args.maskfile)

CONVERSION_DICT={
         'ppn' : 365./1000,
         'P_c' : 1,
         'Z_c' : 1,
         }

MONTH_STRING = ["January","February","March","April","May","June","July","August","September","October","November","December"]
TI = TimeInterval.fromdatetimes(args.starttime,args.endtime)
if args.endtime.year > args.starttime.year:
    req_label=f"{args.starttime.year}_{args.endtime.year}"
    print ("Option MULTI-year")
else:
    req_label=f"{args.starttime.year}"
    print ("Option SINGLE-year")

TL = TimeList.fromfilenames(TI, INPUTDIR,"ave*.nc",filtervar=var)
if TL.inputFrequency is None:
    TL.inputFrequency='monthly'
    print ("inputFrequency forced to monthly because of selection of single time")

#Set the year of interest:
yy1 = TI.start_time.year
yy2 = TI.end_time.year
nyears = yy2 - yy1 + 1

# Number of subbasins to consider:
SUBlist = OGS.P.basin_list[:-2]
nSub   = len(SUBlist)
print ("Subbasins: " + str(nSub))

max_rows=nSub #16 # number of subbasins  

CAFE_all  = np.empty((nyears, nSub))
OCTAC_all = np.empty((nyears, nSub))

CAFE_std_all  = np.empty((nyears, nSub))
OCTAC_std_all = np.empty((nyears, nSub))

# READ OBS DATASETS:

for i, yy in enumerate(range(yy1, yy2 + 1)):

    filename_CAFE = f"ppn_CAFE_mean_16basins_{yy}_annual.txt"
    filename_OCTAC= f"ppn_OCTAC_mean_16basins_{yy}_annual.txt"

    dati1 = np.loadtxt( DIR_OBS / filename_CAFE, skiprows=1, max_rows=nSub, usecols=(1, 2))# , usecols=1 )

    dati2 = np.loadtxt( DIR_OBS / filename_OCTAC, skiprows=1, max_rows=nSub, usecols=(1, 2))#  , usecols=2)

    print (dati1)
    print (dati1.shape)
    CAFE_all[i, :] = dati1[:,0]
    CAFE_std_all[i, :] = dati1[:,1]

    OCTAC_all[i, :] = dati2[:,0]
    OCTAC_std_all[i, :] = dati2[:,1]


CAFE_mean  = np.mean(CAFE_all, axis=0)
OCTAC_mean = np.mean(OCTAC_all, axis=0)

CAFE_std = np.mean(CAFE_std_all, axis=0)
OCTAC_std = np.mean(OCTAC_std_all, axis=0)


req = requestors.Generic_req(TI)
indexes,weights = TL.select(req)


VARCONV=CONVERSION_DICT[var]
# setting up filelist for requested period -----------------
filelist=[]
for k in indexes:
    t = TL.Timelist[k]
    filename = INPUTDIR / ("ave." + t.strftime("%Y%m%d-%H:%M:%S") + "." + var + ".nc")
    filelist.append(filename)
# ----------------------------------------------------------
print ("time averaging ...")
M3d     = TimeAverager3D(filelist, weights, var, TheMask)
print ("... done.")
for il, layer in enumerate(PLOT.layerlist):
   z_mask = PLOT.depthfilters[il]
   z_mask_str = "-%04gm" %z_mask
   Lstr=layer.longname()
   filename = f"{var}_{req_label}_{maptype}{Lstr}{z_mask_str}"
#    outfile=OUTPUTDIR / f"{filename}_PARULA.png"
   outfile=OUTPUTDIR / f"{filename}_BATLOW_3.png"
#    outfile=OUTPUTDIR / f"{filename}_GIST_EARTH.png"
   De      = DataExtractor(TheMask,rawdata=M3d)

   if args.optype=='integral':
       integrated = MapBuilder.get_layer_integral(De, layer)
   else:
       integrated = MapBuilder.get_layer_average(De, layer)
   integrated=integrated * VARCONV


   mask=TheMask.mask_at_level(z_mask)
   clim=PLOT.climlist[il]
   integrated_masked=integrated*mask # taglio il costiero
   integrated_masked[integrated_masked==0]=np.nan # sostituisco gli 0 con i NAN

        
   if (var == "ppn"or var == "Z_c" or var == "P_c"):

# -----------------------------
# DATI (già calcolati)
# -----------------------------
# shape = (16,3)
# colonna 0 = modello
# colonna 1 = CAFE
# colonna 2 = OCTAC

    tablefile = OUTPUTDIR / f"{var}_mean_basin_{yy1}_{yy2}.txt"
    tablefile_PPN_EAN =  OUTPUTDIR / f"{var}_ean_{yy1}_{yy2}.txt"

    rows_names=[sub.name for sub in SUBlist]
    subbasins=[sub.name for sub in SUBlist]
    ppn_submean = np.zeros((nSub,3),np.float32)*np.nan
    ppn_substd  = np.zeros((nSub,3),np.float32)*np.nan
    ppn_ean = np.zeros((2,2),np.float32)*np.nan
    for isub, sub in enumerate(OGS.P):
      if (sub.name != "atl") and (sub.name != "med"):
        S = SubMask(sub, TheMask)
        mask2d=S[0,:,:]
        ppn_submean[isub,0] = np.nanmean(integrated_masked[mask2d])
        ppn_submean[isub,1] = CAFE_mean[isub]
        ppn_submean[isub,2] = OCTAC_mean[isub]
        ppn_substd[isub,0]  = np.nanstd(integrated_masked[mask2d])
        ppn_substd[isub,1]  = CAFE_std[isub]
        ppn_substd[isub,2]  = OCTAC_std[isub]

    x = np.arange(nSub)

# -----------------------------
# PLOT
# -----------------------------
    plt.figure(figsize=(12,6))

    print (np.shape(x))
    print (np.shape(ppn_submean[:,0]))
    print (subbasins)
# ---- MODELLO ----
    plt.plot(x, ppn_submean[:,0], color='tab:blue', linewidth=2, label='Model')

    plt.fill_between( x, ppn_submean[:,0] - ppn_substd[:,0] , ppn_submean[:,0] + ppn_substd[:,0] , color='tab:blue', alpha=0.2)

# ---- CAFE ----
    plt.plot(x,ppn_submean[:,1],  color='tab:orange', linewidth=2, label='CAFE')

    plt.fill_between( x, ppn_submean[:,1] - ppn_substd[:,1] , ppn_submean[:,1] + ppn_substd[:,1],  color='tab:orange', alpha=0.2)

# ---- OCTAC ----
    plt.plot(x, ppn_submean[:,2], color='tab:green', linewidth=2, label='OCTAC')

    plt.fill_between( x, ppn_submean[:,2] - ppn_substd[:,2] , ppn_submean[:,2] + ppn_substd[:,2], color='tab:green', alpha=0.2)

    print ("MODEL")
    print (ppn_submean[:,0])
    print ("CAFE")
    print (ppn_submean[:,1])
    print ("OCTAC")
    print (ppn_submean[:,2])
# -----------------------------
# ASSE X
# -----------------------------
    plt.xticks(x, subbasins, rotation=45,fontsize=15)

    plt.ylabel("NPP",fontsize=15)
    plt.tick_params(axis='both', labelsize=15)
    plt.xlabel("Sub-basins")
    plt.title(f"NPP comparisons JAN{yy1}-DEC{yy2}: MODEL - CAFE - OCTAC")

    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()

    filename2 = f"{var}_{req_label}_comparisons"
    outfile=OUTPUTDIR / f"{filename2}.png"
    plt.savefig(outfile)
