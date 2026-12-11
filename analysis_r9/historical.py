"""Transcriptions from thesis and source workbook summaries; raster digitisation is not FEM solver data."""
import numpy as np
import pandas as pd

def tables():
    ex=pd.DataFrame([(i/10,h*60,t-25) for h,row in enumerate([[26.8,29.6,33.5,37.4,46.1,48.7,56.8,65.8,69.4],[27.1,30.5,32.8,37.4,45.5,50.3,57,67.5,74.1],[27.4,29.8,34.4,37.8,44.7,50,59.4,69.2,72.7],[27.8,30.4,34.5,38.2,44.3,51.3,58.7,69.5,73.5],[27.8,30.5,35.2,38.2,44.6,49.9,60.3,69,73.8]],1) for i,t in enumerate(row,2)],columns=['current_A','heating_s','rise_K'])
    ex['source']='Thesis Table 2 / INDICON Table II; ambient 25 C'
    sodium=pd.DataFrame([(T,v,a,b) for T,th,wb in [(250,[253,252.8,246.97,243.9,240.3,np.nan],[291,279,279,272,291,289]),(350,[243.1,241.7,237.9,237.6,234.5,np.nan],[270,288,274,300,278,272])] for v,a,b in zip([0,3,4,5,6,7],th,wb)],columns=['T','v','thesis_ms','workbook_summary_ms'])
    sodium['source']='Thesis Table 7; original Sodium_Insitu@Amb* all_vel.xlsx Summary sheets'
    fem=pd.DataFrame({'T':[150,250,350,450,550],'fem_s':[73.2,51.3,37,27.5,19.8],'experimental_s':[70.32,43.16,31.48,27.25,21.6]});fem['relative_difference_pct']=100*(fem.fem_s/fem.experimental_s-1)
    # Fig 51 y=415.5 at .4, y=29.5 at 2.2; Fig 53 y=402.5 at .34, y=13.5 at .54. Duplicate 10k retained.
    dig=pd.DataFrame([(51,h,y,.4+(415.5-y)*1.8/386,2*1.8/386) for h,y in zip(range(1000,10001,1000),[52,256,299,332,349,363,379,383,387,391.5])]+[(53,h,y,.34+(402.5-y)*.2/389,2*.2/389) for h,y in zip(range(10000,60001,10000),[53.5,248.5,306.5,326,365,384.5])],columns=['figure','h_W_m2K','marker_y_px','t63_s','digitisation_s'])
    return ex,sodium,fem,dig
