"""Bingerville Ozone v0.2.0: reproducible diagnostic screening. Local processing only; never uploads data."""
import argparse, hashlib, json, re, zipfile, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from collections import Counter

P=argparse.ArgumentParser(description=__doc__)
P.add_argument('source',type=Path,help='Original 7z archive or its extracted directory containing Brt*.zip')
P.add_argument('--out',type=Path,default=Path('results'))
P.add_argument('--upper',type=float,default=150,help='Provisional upper screening threshold in native units, NOT a validated physical limit')
P.add_argument('--coverage',type=float,default=.75,help='Minimum hourly fraction of nominal 10 s samples and daily fraction of valid hours')
P.add_argument('--unit',default='ppb',help='Use ppb only once confirmed by instrument documentation')
P.add_argument('--dpi',type=int,default=600)
P.add_argument('--dataset-doi',default='10.5281/zenodo.25246441',help='Version-specific dataset DOI; override for other versions')
P.add_argument('--diagnostic-age',type=int,default=360)
a=P.parse_args(); assert 0<a.coverage<=1; assert a.upper>0
out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True); figs=out/'figures'; figs.mkdir(exist_ok=True); tables=out/'tables';tables.mkdir(exist_ok=True)
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(df,name,index=True):df.to_csv(tables/name,index=index)
def ingest(root):
 rows={'X':[],'Y':[],'E':[]}; inv=[]; errors=[]; headers={}; hashes=[]
 for z in sorted(root.rglob('*.zip')):
  if not z.name.startswith('Brt'):continue
  hashes.append({'file':str(z.relative_to(root)),'sha256':digest(z),'bytes':z.stat().st_size})
  with zipfile.ZipFile(z) as f:
   bad=f.testzip()
   if bad:raise ValueError(f'Corrupt ZIP: {z.name}/{bad}')
   for name in f.namelist():
    kind=Path(name).name[:1]
    if kind not in rows:continue
    lines=f.read(name).decode('ascii').splitlines(); headers.setdefault(kind,set()).add(lines[0]); n=0
    for num,line in enumerate(lines[1:],2):
     parts=line.split(); expected={'X':3,'Y':12,'E':2}[kind]
     if len(parts)!=expected:errors.append((z.name,name,num,line));continue
     rows[kind].append(parts+[z.name,name,num]);n+=1
    inv.append({'zip':z.name,'member':name,'type':kind,'records':n,'header':lines[0]})
 for kind,hh in headers.items():
  if len(hh)!=1:raise ValueError(f'Inconsistent headers {kind}: {hh}')
 cols={'X':['timestamp','o3_raw','pressure_raw'],'Y':['timestamp','flag','flowA','flowB','bkg','coef','benchT','O3lampT','lampT','lampSetting','cellAInt','cellBInt'],'E':['timestamp','event']}
 frames={}
 for k,r in rows.items():
  d=pd.DataFrame(r,columns=cols[k]+['source_zip','source_member','source_line']);d['timestamp']=pd.to_datetime(d.timestamp,format='%d/%m/%Y,%H:%M:%S',errors='raise')
  for col in cols[k][1:]:
   if col not in ['flag','event']:d[col]=pd.to_numeric(d[col],errors='raise')
  frames[k]=d.sort_values('timestamp').reset_index(drop=True)
 save(pd.DataFrame(inv),'inventory.csv',False);save(pd.DataFrame(hashes),'sha256_inner_archives.csv',False);save(pd.DataFrame(errors,columns=['zip','file','line','content']),'parse_errors.csv',False)
 return frames,pd.DataFrame(inv),len(errors)
if a.source.is_dir(): frames,inv,nerrors=ingest(a.source)
else:
 import py7zr
 (out/'source_sha256.txt').write_text(digest(a.source)+'  '+a.source.name+'\n',encoding='utf-8')
 with tempfile.TemporaryDirectory() as tmp:
  with py7zr.SevenZipFile(a.source,'r') as z:z.extractall(tmp)
  frames,inv,nerrors=ingest(Path(tmp))
# Decode C-Link flags per manufacturer manual B-11, Fig B-1 (firmware equivalence pending).
d,y,e=(frames[k].copy() for k in 'XYE')
for t in (d,y,e): t['timestamp']=t.timestamp.dt.tz_localize('UTC')
y['missing_diag']=y.flag.eq('99999999')|~y.flag.str.fullmatch('[0-9a-fA-F]{8}')
w=y.flag.map(lambda x:int(x,16) if re.fullmatch('[0-9a-fA-F]{8}',x) else 0).to_numpy(dtype=np.uint32)
fields={'bench_temp':0,'bench_lamp_temp':2,'ozonator_lamp_temp':4,'pressure':6,'flow_a':8,'flow_b':10,'intensity_a':12,'intensity_b':14}
for n,i in fields.items():y['alarm_'+n]=pd.Series((w>>i)&3).where(~y.missing_diag).astype('Int64')
y['gas_mode']=pd.Series((w>>21)&7).where(~y.missing_diag).astype('Int64');y['gas_unit']=pd.Series((w>>18)&3).where(~y.missing_diag).astype('Int64');y['concentration_alarm']=pd.Series((w>>30)&3).where(~y.missing_diag).astype('Int64')
y['any_alarm']=y[['alarm_'+k for k in fields]+['concentration_alarm']].fillna(0).ne(0).any(axis=1)
y['zero_signal']=y[['flowA','flowB','cellAInt','cellBInt','benchT','lampT']].le(0).any(axis=1)&~y.missing_diag
y['nonambient']=y.gas_mode.fillna(0).ne(0)|y.gas_unit.fillna(0).ne(0)
# Causal match within 6 min, without crossing a >60 s gap in X.
delta=d.timestamp.diff().dt.total_seconds();d['segment']=delta.gt(60).cumsum();d['segment_start']=d.groupby('segment').timestamp.transform('min')
cols=['missing_diag','any_alarm','zero_signal','nonambient']; d=pd.merge_asof(d,y[['timestamp','flag']+cols].rename(columns={'timestamp':'diagnostic_timestamp'}),left_on='timestamp',right_on='diagnostic_timestamp',direction='backward',tolerance=pd.Timedelta(seconds=a.diagnostic_age))
d['diagnostic_age_s']=(d.timestamp-d.diagnostic_timestamp).dt.total_seconds();d['diagnostic_available']=d.diagnostic_timestamp.notna()&d.diagnostic_timestamp.ge(d.segment_start)
for c in cols:d[c]=d[c].eq(True)&d.diagnostic_available
d['unknown_diag']=~d.diagnostic_available|d.missing_diag
d['negative']=d.o3_raw.lt(0);d['above_screen']=d.o3_raw.gt(a.upper);d['duplicate']=d.timestamp.duplicated(keep=False)
for name,event,mins in [('startup30','DemarrageSystemePAES',30),('startup60','DemarrageSystemePAES',60),('lamp30','Lampe_O3_HS',30),('blocked30','O3_BLOQUE',30)]:
 d[name]=False
 for t in e.loc[e.event.eq(event),'timestamp']:d.loc[d.timestamp.between(t,t+pd.Timedelta(minutes=mins),inclusive='left'),name]=True
base=~d.duplicate&d.o3_raw.between(0,a.upper); phys=~(d.zero_signal|d.nonambient|d.missing_diag);event=~(d.startup30|d.lamp30|d.blocked30)
sc={'raw':~d.duplicate,'v01':base,'candidate':base&phys&event,'negative_minus5':~d.duplicate&d.o3_raw.between(-5,a.upper)&phys&event,'upper100':~d.duplicate&d.o3_raw.between(0,100)&phys&event,'upper200':~d.duplicate&d.o3_raw.between(0,200)&phys&event,'startup60':base&phys&~(d.startup60|d.lamp30|d.blocked30)}
sc['known_diag']=sc['candidate']&~d.unknown_diag;sc['no_alarm']=sc['known_diag']&~d.any_alarm
for n,m in sc.items():d['pass_'+n]=m;d['o3_'+n]=d.o3_raw.where(m)
s=d.set_index('timestamp');h=pd.DataFrame(index=s.resample('h').size().index);day=pd.DataFrame(index=h.resample('D').size().index);di=pd.DataFrame(index=pd.Index(range(24),name='hour_utc'));sens=[]
for n,m in sc.items():
 g=s['o3_'+n].resample('h');h[n+'_count']=g.count();h[n]=g.mean().where(g.count()>=np.ceil(360*a.coverage));dg=h[n].resample('D');day[n+'_hours']=dg.count();day[n]=dg.mean().where(dg.count()>=np.ceil(24*a.coverage));q=h.groupby(h.index.hour)[n];di[n]=q.mean();di[n+'_n']=q.count();sens.append(dict(scenario=n,n_native=int(m.sum()),native_mean_ppb=float(d.loc[m,'o3_raw'].mean()),valid_hours=int(h[n].count()),valid_days=int(day[n].count()),mean_hourly_ppb=float(h[n].mean()),mean_daily_ppb=float(day[n].mean()),diurnal_min_ppb=float(di[n].min()),diurnal_max_ppb=float(di[n].max())))
q=h.groupby(h.index.hour).candidate;di['median']=q.median();di['p25']=q.quantile(.25);di['p75']=q.quantile(.75);di['sd']=q.std();day['coverage_raw_pct']=h.raw_count.resample('D').sum()/8640*100;day['coverage_candidate_pct']=h.candidate_count.resample('D').sum()/8640*100;day['min_hour']=h.candidate.resample('D').min().where(day.candidate.notna());day['max_hour']=h.candidate.resample('D').max().where(day.candidate.notna());r=h.candidate.rolling(8,min_periods=6).mean();r.iloc[:7]=np.nan;day['MDA8_windows']=r.resample('D').count();day['MDA8_candidate']=r.resample('D').max().where(day.MDA8_windows>=18)
mon=h.groupby([h.index.strftime('%Y-%m'),h.index.hour]).candidate.agg(['mean','count']);mon.index.names=['month','hour_utc'];heat=h.assign(date=h.index.normalize(),hour=h.index.hour).pivot(index='date',columns='hour',values='candidate').reindex(index=day.index,columns=range(24));wk=day.groupby(day.index.dayofweek).candidate.agg(['count','mean','median','std']);wk.index.name='weekday_0_monday'
for period,den in [('1min',6),('10min',60)]:
 t=s.o3_candidate.resample(period).agg(['count','mean','min','max']);t['coverage_pct']=100*t['count']/den;t['candidate_mean']=t['mean'].where(t['count']>=np.ceil(den*a.coverage));save(t,period+'.csv')
fc=y.groupby('flag').agg(n=('flag','size'),missing=('missing_diag','sum'),zero_signal=('zero_signal','sum'),bench_min=('benchT','min'),bench_max=('benchT','max'),cellB_min=('cellBInt','min'),cellB_max=('cellBInt','max')).join(y.groupby('flag')[['alarm_'+k for k in fields]+['gas_mode','gas_unit','concentration_alarm']].first()); flags=['negative','above_screen','duplicate','unknown_diag','missing_diag','zero_signal','nonambient','any_alarm','startup30','startup60','lamp30','blocked30'];counts={k:int(d[k].sum()) for k in flags}
for obj,n,idx in [(d,'L1_native_candidate_flags.csv.gz',False),(y,'diagnostics_decoded.csv',False),(e,'instrument_events.csv',False),(h,'hourly.csv',True),(day,'daily.csv',True),(di,'diurnal.csv',True),(mon,'diurnal_by_month.csv',True),(wk,'weekday.csv',True),(heat,'hourly_heatmap.csv',True),(pd.DataFrame(sens),'sensitivity.csv',False),(fc,'diagnostic_flag_summary.csv',True),(pd.Series(counts,name='n'),'flag_counts.csv',True),(d.loc[d.above_screen|d.o3_raw.lt(-5)],'extreme_review.csv',False)]:save(obj,n,idx)
summary={'version':'0.2.0','units':'ppb','timezone':'UTC','n_raw':len(d),'first':str(d.timestamp.min()),'last':str(d.timestamp.max()),'n_diagnostics':len(y),'n_events':len(e),'diagnostic_missing_rows':int(y.missing_diag.sum()),'diagnostic_alarms_rows':int(y.any_alarm.sum()),'diagnostic_zero_signal_rows':int(y.zero_signal.sum()),'diagnostic_coverage_pct':float((~d.unknown_diag).mean()*100),'flag_counts':counts,'scenarios':sens,'candidate_min_hour':int(di.candidate.idxmin()),'candidate_max_hour':int(di.candidate.idxmax()),'candidate_mda8_days':int(day.MDA8_candidate.count()),'coverage_threshold':a.coverage,'diagnostic_age_s':a.diagnostic_age,'n_zip':int(inv.zip.nunique()),'parse_errors':nerrors,'status':'provisional; no metrological validation or public release'}
(out/'audit_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf8')
# Scientific figure exports with provenance.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
def setup(title,size=(9.2,4.6)):
 f,ax=plt.subplots(figsize=size,layout='constrained');ax.set_title(title,loc='left',fontweight='bold');ax.grid(axis='y',alpha=.18);return f,ax
def finish(f,name):
 f.get_layout_engine().set(rect=(0,.08,1,.92));f.text(.015,.025,'Data: Julien Bahino | UFHB / LASMES | DACCIWA | analysis v0.2.0 | '+('DOI: '+a.dataset_doi if a.dataset_doi else 'DOI pending')+' | provisional QA/QC',fontsize=7,ha='left')
 for ext in ['png','pdf','svg']:f.savefig(figs/f'{name}.{ext}',dpi=a.dpi)
 plt.close(f)
def dates(ax):
 loc=mdates.AutoDateLocator(minticks=4,maxticks=8);ax.xaxis.set_major_locator(loc);ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc));ax.set_xlabel('Date (UTC)')
label='Ozone mixing ratio (ppb)'
f,ax=setup('01  Native observations and candidate exclusions');ax.scatter(d.timestamp,d.o3_raw,s=.5,alpha=.3,rasterized=True,label='Raw');bad=d[~d.pass_candidate];ax.scatter(bad.timestamp,bad.o3_raw,s=2,alpha=.35,rasterized=True,label='Excluded in candidate');ax.set_ylabel(label);dates(ax);ax.legend();finish(f,'01_native_series')
f,ax=setup('02  Hourly ozone');ax.plot(h.index,h.candidate,lw=.8);ax.set_ylabel(label);dates(ax);finish(f,'02_hourly_series')
f,ax=setup('03  Mean diurnal ozone cycle');ax.fill_between(di.index,di.p25,di.p75,alpha=.18,label='Interquartile range');ax.plot(di.index,di.candidate,'o-',ms=3,label='Candidate mean');ax.plot(di.index,di['median'],'--',label='Median');ax.set(xlabel='Local time (UTC+0)',ylabel=label,xticks=range(0,24,3));ax.legend();finish(f,'03_diurnal_cycle')
f,ax=setup('04  Daily ozone variability');ax.vlines(day.index,day.min_hour,day.max_hour,alpha=.4,label='Hourly min–max');ax.plot(day.index,day.candidate,'o-',ms=3,label='Daily mean');ax.set_ylabel(label);dates(ax);ax.legend();finish(f,'04_daily_variability')
f,ax=setup('05  Daily nominal sample completeness');ax.bar(day.index,day.coverage_raw_pct,alpha=.35,label='Raw');ax.bar(day.index,day.coverage_candidate_pct,width=.55,label='Candidate');ax.axhline(a.coverage*100,ls='--',color='gray');ax.set(ylabel='Completeness (%)',ylim=(0,105));dates(ax);ax.legend();finish(f,'05_data_availability')
f,ax=setup('06  Ozone by day and hour',(9,6));cm=plt.colormaps['viridis'].copy();cm.set_bad('#e7e7e7');im=ax.imshow(heat,aspect='auto',interpolation='none',cmap=cm);ax.set(xticks=range(0,24,3),xlabel='Hour (UTC)',yticks=np.arange(0,len(heat),7),yticklabels=[x.strftime('%d %b') for x in heat.index[::7]]);ax.grid(False);f.colorbar(im,ax=ax,label=label);finish(f,'06_hourly_heatmap')
f,ax=setup('07  Monthly diurnal cycles');
for month,g in mon.groupby(level=0):ax.plot(g.index.get_level_values(1),g['mean'],'o-',ms=3,label=month)
ax.set(xlabel='Local time (UTC+0)',ylabel=label,xticks=range(0,24,3));ax.legend();finish(f,'07_monthly_diurnal')
f,ax=setup('08  Distribution of candidate hourly ozone');ax.hist(h.candidate.dropna(),bins=30,edgecolor='white');ax.set(xlabel=label,ylabel='Hours');finish(f,'08_hourly_distribution')
f,ax=setup('09  Exploratory daily maximum rolling 8-hour ozone');ax.plot(day.index,day.MDA8_candidate,'o-',ms=3);ax.set_ylabel(label);dates(ax);finish(f,'09_mda8_exploratory')
f,ax=setup('10  Instrument event chronology');ec=e.groupby([e.timestamp.dt.normalize(),'event']).size().unstack(fill_value=0).reindex(day.index,fill_value=0);bottom=np.zeros(len(ec));
for col in ec:ax.bar(ec.index,ec[col],bottom=bottom,label=col);bottom+=ec[col].to_numpy()
ax.set_ylabel('Logged events');dates(ax);ax.legend(fontsize=7,ncol=2);finish(f,'10_instrument_events')
f,ax=setup('11  Diurnal sensitivity to screening choices');
for n in ['raw','v01','candidate','known_diag','no_alarm']:ax.plot(di.index,di[n],label=n,lw=1.5)
ax.set(xlabel='Local time (UTC+0)',ylabel=label,xticks=range(0,24,3));ax.legend(fontsize=8,ncol=2);finish(f,'11_qc_sensitivity')
f,ax=setup('12  Optical cell diagnostic intensity');v=y[~y.missing_diag];ax.scatter(v.timestamp,v.cellAInt,s=2,label='Cell A');ax.scatter(v.timestamp,v.cellBInt,s=2,label='Cell B');ax.set_ylabel('Native diagnostic intensity');dates(ax);ax.legend();finish(f,'12_optical_diagnostics')
f,ax=setup('13  Optical bench temperature');ax.scatter(v.timestamp,v.benchT,s=3);ax.set_ylabel('Temperature (°C)');dates(ax);finish(f,'13_bench_temperature')
print(json.dumps(summary,indent=2,ensure_ascii=False))
