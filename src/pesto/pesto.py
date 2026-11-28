import numpy as np
import pandas as pd
import os
from astropy.io import fits
from tess_stars2px import tess_stars2px_function_entry
import astropy.constants as astrocon
import scipy.special as sc
import scipy.integrate as integrate
import matplotlib.pyplot as plt
from tqdm import tqdm
from pathlib import Path
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import Normalize
from multiprocessing import Pool
from itertools import product
from importlib.resources import files
import warnings
warnings.filterwarnings('ignore')
import matplotlib
matplotlib.use("Agg")

gamma = pd.read_csv(files("pesto").joinpath("tables/gamma_coeffs.csv"))

occ_fgk=pd.read_csv(files("pesto").joinpath("tables/occurrence_rates_extrapolated_hsu.csv"))
occ_m=pd.read_csv(files("pesto").joinpath("tables/occurrence_rates_extrapolated_dressing.csv"))

occ_fgk['FGK_prob']=occ_fgk["occ_Computed"]/np.sum(occ_fgk["occ_Computed"])
occ_m['M_prob']=occ_m["M_Computed"]/np.sum(occ_m["M_Computed"])

radius_bins=[0.3, 0.4, 0.5, 0.71, 1, 1.41, 2, 2.83, 4, 5.66, 8, 11.31, 16]
period_bins=[0.5, 0.78, 1.56, 3.13, 6.25, 12.5, 25, 50, 100, 200, 400, 800, 1600]

df_global=None

possible_sectors = np.arange(1, 99, 1)
possible_cameras = np.arange(1, 5, 1)
possible_ccds    = np.arange(1, 5, 1)

tess_timestamps = {}
for a, b, c in product(possible_sectors, possible_cameras, possible_ccds):
    path = files('pesto').joinpath(f"tess_timestamps/{a}_{b}_{c}.csv")
    if not path.exists(): 
        continue
    tess_timestamps[f"{a}_{b}_{c}"] = pd.read_csv(path)

def compute_duration(M_star, per, R_star, rprs, b):
    sma = (M_star * (per/365.25)**2)**(1./3) # in AU
    inc = np.arccos(b *  R_star / (215.*sma))
    sinterm = R_star/(sma*215.) * np.sqrt((1 + rprs)**2 - b**2)/np.sin(inc)
    dur = 24*per/np.pi * np.arcsin(sinterm)
    return dur

def compute_depth(Rp, Rs):
    return (Rp*astrocon.R_earth.value/(Rs*astrocon.R_sun.value))**2*1e6

def gamma_prob_det(SN, a, b, c):
    a = float(a.iloc[0])
    b = float(b.iloc[0])
    c = float(c.iloc[0])
    return (c/(np.power(b, a)*sc.gamma(a)))*integrate.quad(lambda x: np.power(x, a-1)*np.exp(-x/b), 0, SN)[0]

def assign_type(T_eff_star):
    if T_eff_star >= 10050.:
        spectral_type = 'OB'
    if 7280. <= T_eff_star < 10050.:
        spectral_type = 'A'
    if 6050. <= T_eff_star < 7280.:
        spectral_type = 'F'
    if 5030. <= T_eff_star < 6050.:
        spectral_type = 'G'
    if 3770. <= T_eff_star < 5030.:
        spectral_type = 'K'
    if T_eff_star < 3770.:
        spectral_type = 'M'
    return spectral_type

def semi_major_axis(Per, Ms):
    a=((Per*24*3600)**2*astrocon.G.value*Ms*astrocon.M_sun.value/4/np.pi**2)**(1/3)
    return a

def impact_par(a,cos_incl,Rs,ecc,omega):
    b=a*cos_incl/Rs/astrocon.R_sun.value*(1-ecc**2)/(1+ecc*np.sin(omega))
    return b

def create_timestamps_plato(n_quarters, cadence):
    timestamps=[]
    for i in range (0,n_quarters):
        timestamps.extend(np.arange((i)*7776000/(24*60*60)+1,(i+1)*7776000/(24*60*60),cadence/(24*60*60)))
    return timestamps

def get_timestamps_tess(sectors, cameras, ccds):
    arrays = []
    for a, b, c in zip(sectors, cameras, ccds):
        key = f"{a}_{b}_{c}"
        if key in tess_timestamps:           
            arrays.append(tess_timestamps[key].to_numpy().ravel())
    return np.sort(np.concatenate(arrays)) if arrays else np.array([])

def lognuniform(low=0, high=1, size=None, base=2):
    return np.power(base, np.random.uniform(low, high, size))

def count_covered_transits(timestamps,duration,cadence,period,depth,coverage_threshold,plato_noise,seed,tess):
    rng = np.random.default_rng(seed)
    timestamps=np.array(timestamps)
    if (period >10) and tess:
        t0s=rng.uniform(0,period,size=10)
    else:
        t0s=rng.uniform(0,period,size=1)
    expected_points = duration/24/(cadence/(24*60*60))
    loop_snrs, loop_transits=[],[]
    for t0 in t0s:
        n_min = int(np.floor((timestamps.min() - t0) / period)) - 1
        n_max = int(np.ceil((timestamps.max() - t0) / period)) + 1
        epochs = np.arange(n_min, n_max + 1)
        flux=np.zeros(len(timestamps))
        transit_times = t0 + epochs * period
        snrs=[]
        n_transits=[]
        for tc in transit_times:
            transit_start = tc - duration/24/2
            transit_end = tc + duration/24/2
            in_transit = ((timestamps >= transit_start) &(timestamps <= transit_end))
            t_in = timestamps[in_transit]
            if len(t_in)/expected_points<coverage_threshold:
                continue
            else:
                snr=depth*np.sqrt(duration)/(plato_noise)
                snrs.append(snr)
                n_transits.append(1)
        loop_snrs.append(np.sqrt(np.sum(np.square(snrs))))
        loop_transits.append(len(n_transits))
    return np.mean(loop_snrs), np.rint(np.mean(loop_transits))

def compute_sensitivity_plato(Rstar,Mstar,total_planets,noise,t_obs,cadence,window):
    seed_sequence = np.random.SeedSequence()
    seeds = seed_sequence.spawn(1)
    timestamps=create_timestamps_plato(t_obs,cadence)
    Rstar=Rstar
    Mstar=Mstar
    total_planets=total_planets
    n_planet=0
    periods=lognuniform(np.log2(0.5), np.log2(1600), size=total_planets, base=2)
    radii=lognuniform(np.log2(0.3), np.log2(16), size=total_planets, base=2)
    headers=['period','radius','snr','transit','det']
    results=pd.DataFrame(columns = headers)
    with tqdm(total=total_planets) as pbar:
        while n_planet<total_planets:
            period=periods[n_planet]
            radius=radii[n_planet]
            depth=compute_depth(radius, Rstar)
            dur=compute_duration(Mstar, period, Rstar, np.sqrt(depth/1e6), 0)
            snr, transits=count_covered_transits(timestamps,dur,cadence,period,depth,0.8,noise,seeds[0],tess=False)
            if transits>36:
                gamma_row=gamma[gamma['N']==37]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            elif transits<1:
                p_det=0
            else:
                gamma_row=gamma[gamma['N']==transits]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            added_row=pd.DataFrame([{'period': period, 'radius': radius, 'snr':snr, 'transits':transits,'det':p_det}])
            results= pd.concat([results, added_row])
            n_planet+=1
            pbar.update(1)
            percent = int(100 * n_planet / total_planets)
            window.write_event_value("-PROGRESS-", percent)
    return results

def compute_sensitivity_tess(pic,Rstar,Mstar,RA,Dec,total_planets,noise_tess,window):
    seed_sequence = np.random.SeedSequence()
    seeds = seed_sequence.spawn(1)
    result=tess_stars2px_function_entry(pic, RA,Dec)
    sectors = np.asarray(result[3])
    cameras = np.asarray(result[4])
    ccds    = np.asarray(result[5])
    mask_pm  = sectors < 27
    mask_em1 = (sectors > 26) & (sectors < 56)
    mask_em2 = sectors > 55
    sectors_pm,  cameras_pm,  ccds_pm  = sectors[mask_pm],  cameras[mask_pm],  ccds[mask_pm]
    sectors_em1, cameras_em1, ccds_em1 = sectors[mask_em1], cameras[mask_em1], ccds[mask_em1]
    sectors_em2, cameras_em2, ccds_em2 = sectors[mask_em2], cameras[mask_em2], ccds[mask_em2]
    timestamps_pm  = get_timestamps_tess(sectors_pm,  cameras_pm,  ccds_pm)
    timestamps_em1 = get_timestamps_tess(sectors_em1, cameras_em1, ccds_em1)
    timestamps_em2 = get_timestamps_tess(sectors_em2, cameras_em2, ccds_em2)
    Rstar=Rstar
    Mstar=Mstar
    n_planet=0
    periods=lognuniform(np.log2(0.5), np.log2(1600), size=total_planets, base=2)
    radii=lognuniform(np.log2(0.3), np.log2(16), size=total_planets, base=2)
    headers=['period','radius','snr','transit','det']
    results=pd.DataFrame(columns = headers)
    with tqdm(total=total_planets) as pbar:
        while n_planet<total_planets:
            period=periods[n_planet]
            radius=radii[n_planet]
            depth=compute_depth(radius, Rstar)
            dur=compute_duration(Mstar, period, Rstar, np.sqrt(depth/1e6), 0)
            if len(timestamps_pm)==0:
                snr_pm, transits_pm=0,0
            else:
                snr_pm, transits_pm=count_covered_transits(timestamps_pm,dur,1800,period,depth,0.8,noise_tess,seeds[0],tess=True)
            if len(timestamps_em1)==0:
                snr_em1, transits_em1=0,0
            else:
                snr_em1, transits_em1=count_covered_transits(timestamps_em1,dur,600,period,depth,0.8,noise_tess,seeds[0],tess=True)
            if len(timestamps_em2)==0:
                snr_em2, transits_em2=0,0
            else:
                snr_em2, transits_em2=count_covered_transits(timestamps_em2,dur,200,period,depth,0.8,noise_tess,seeds[0],tess=True)
            
            transits=transits_pm+transits_em1+transits_em2
            snr=np.sqrt(snr_pm**2+snr_em1**2+snr_em2**2)
            if transits>36:
                gamma_row=gamma[gamma['N']==37]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            elif transits<1:
                p_det=0
            else:
                gamma_row=gamma[gamma['N']==transits]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            added_row=pd.DataFrame([{'period': period, 'radius': radius, 'snr':snr, 'transits':transits,'det':p_det}])
            results= pd.concat([results, added_row])
            n_planet+=1
            pbar.update(1)
            percent = int(100 * n_planet / total_planets)
            window.write_event_value("-PROGRESS-", percent)
    return results

def compute_sensitivity_tess_plato(pic,Rstar,Mstar,RA,Dec,total_planets,noise_tess,noise_plato,plato_cadence,t_obs,window):
    seed_sequence = np.random.SeedSequence()
    seeds = seed_sequence.spawn(1)
    result=tess_stars2px_function_entry(pic, RA,Dec)
    sectors = np.asarray(result[3])
    cameras = np.asarray(result[4])
    ccds    = np.asarray(result[5])
    mask_pm  = sectors < 27
    mask_em1 = (sectors > 26) & (sectors < 56)
    mask_em2 = sectors > 55
    sectors_pm,  cameras_pm,  ccds_pm  = sectors[mask_pm],  cameras[mask_pm],  ccds[mask_pm]
    sectors_em1, cameras_em1, ccds_em1 = sectors[mask_em1], cameras[mask_em1], ccds[mask_em1]
    sectors_em2, cameras_em2, ccds_em2 = sectors[mask_em2], cameras[mask_em2], ccds[mask_em2]
    timestamps_pm  = get_timestamps_tess(sectors_pm,  cameras_pm,  ccds_pm)
    timestamps_em1 = get_timestamps_tess(sectors_em1, cameras_em1, ccds_em1)
    timestamps_em2 = get_timestamps_tess(sectors_em2, cameras_em2, ccds_em2)
    timestamps_plato=np.array(create_timestamps_plato(t_obs,plato_cadence))+2461496.5
    Rstar=Rstar
    Mstar=Mstar
    n_planet=0
    periods=lognuniform(np.log2(0.5), np.log2(1600), size=total_planets, base=2)
    radii=lognuniform(np.log2(0.3), np.log2(16), size=total_planets, base=2)
    headers=['period','radius','snr','transit','det']
    results=pd.DataFrame(columns = headers)
    with tqdm(total=total_planets) as pbar:
        while n_planet<total_planets:
            period=periods[n_planet]
            radius=radii[n_planet]
            depth=compute_depth(radius, Rstar)
            dur=compute_duration(Mstar, period, Rstar, np.sqrt(depth/1e6), 0)
            if len(timestamps_pm)==0:
                snr_pm, transits_pm=0,0
            else:
                snr_pm, transits_pm=count_covered_transits(timestamps_pm,dur,1800,period,depth,0.8,noise_tess,seeds[0],tess=True)
            if len(timestamps_em1)==0:
                snr_em1, transits_em1=0,0
            else:
                snr_em1, transits_em1=count_covered_transits(timestamps_em1,dur,600,period,depth,0.8,noise_tess,seeds[0],tess=True)
            if len(timestamps_em2)==0:
                snr_em2, transits_em2=0,0
            else:
                snr_em2, transits_em2=count_covered_transits(timestamps_em2,dur,200,period,depth,0.8,noise_tess,seeds[0],tess=True)
            snr_plato, transits_plato=count_covered_transits(timestamps_plato,dur,plato_cadence,period,depth,0.8,noise_plato,seeds[0],tess=False)
            transits=transits_pm+transits_em1+transits_em2+transits_plato
            snr=np.sqrt(snr_pm**2+snr_em1**2+snr_em2**2+snr_plato**2)
            if transits>36:
                gamma_row=gamma[gamma['N']==37]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            elif transits<1:
                p_det=0
            else:
                gamma_row=gamma[gamma['N']==transits]
                p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
            added_row=pd.DataFrame([{'period': period, 'radius': radius, 'snr':snr, 'transits':transits,'det':p_det}])
            results= pd.concat([results, added_row])
            n_planet+=1
            pbar.update(1)
            percent = int(100 * n_planet / total_planets)
            window.write_event_value("-PROGRESS-", percent)
    return results

def bin_sensitivity(results):
    headers=['period_low','period_up','radius_low','radius_up','snr','transits']
    binned_table=pd.DataFrame(columns = headers)
    for i in range(0,len(period_bins)-1) :
        for j in range(0,len(radius_bins)-1):
            planets=[]
            period_low=period_bins[i]
            period_up=period_bins[i+1]
            radius_low=radius_bins[j]
            radius_up=radius_bins[j+1]
            sample=results[(results['period']>period_low)&(results['period']<=period_up)&(results['radius']>radius_low)&(results['radius']<=radius_up)]
            added_row=pd.DataFrame([{'period_low':period_low,'period_up':period_up,'radius_low':radius_low,'radius_up':radius_up,'snr':np.mean(sample['snr']),'transits':np.mean(sample['transits']),'det':np.mean(sample['det'])}])
            binned_table= pd.concat([binned_table, added_row])
    return binned_table

def plot_sensitivity(results, pic,name, t_obs,output_folder,added_planets,solar_system):
    fig, ax = plt.subplots(figsize=(5, 5))
    norm = Normalize(vmin=0,vmax=1)
    cmap = plt.cm.inferno
    results["y"] = (results["radius_low"] + results["radius_up"]) / 2
    results["x"] = (results["period_low"] + results["period_up"]) / 2
    Z = results.pivot(index="y", columns="x", values="det")
    Z = Z.iloc[:, ::-1].cummax(axis=1).iloc[:, ::-1]
    Z = Z.cummax(axis=0)
    X = Z.columns.values
    Y = Z.index.values
    cs=ax.contourf(X, Y, Z.values,cmap=cmap,levels=np.arange(0, 1.1,0.2))
    fig.colorbar(cs,label='Sensitivity')
    if solar_system:
        ax.scatter(88,0.383, marker=u'$\u263F$',s=100,zorder=2,c="cyan",label="Mercury")
        ax.scatter(224.7,0.949, marker=u'$\u2640$',s=100,zorder=2,c="cyan",label="Venus")
        ax.scatter(365.25,1, marker=r'$\oplus$',s=100,zorder=2,c="cyan", label="Earth")
        ax.scatter(687,0.532, marker=u'$\u2642$',s=100,zorder=2,c="cyan",label="Mars")
    if len(added_planets)>0:
        transit=added_planets[added_planets['Detection Method']=='Transit']
        ax.scatter(transit['Period (d)'],transit['Radius (REarth)'],marker='*',s=100,c='cyan')
        rv=added_planets[added_planets['Detection Method']=='RV Only']
        for period in rv['Period (d)'].values:
            ax.axvline(period,c='cyan')
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Period (days)")
    ax.set_ylabel(r"Radius (R$_\oplus$)")
    plt.savefig(output_folder+f'/{pic}_sensitivitygrid_{name}.pdf',bbox_inches='tight')
    plt.close()

def sens_main(output_folder, df, pic, tess, plato, tess_plato,n_planets, t_obs, binned,added_planets,save_figure, save_table, solar_system, window, confirm_star=None):
    row = df[df['PICid'] == pic]
    Rstar = np.float64(row['Radius'].iloc[0])
    Mstar = np.float64(row['Mass'].iloc[0])
    RA = np.float64(row['RAdeg'].iloc[0])
    Dec = np.float64(row['DEdeg'].iloc[0])
    TMag=np.float64(row['Tmag'].iloc[0])
    noise_tess_2hr=21.121312392413166+81.57503097889561*10**(0.2*(TMag-10))+31.121851580952583*10**(0.4*(TMag-10))
    noise_tess=noise_tess_2hr*np.sqrt(2)
    noise_plato = np.float64(row['BOLrandomSysNSRNCAM_T'].iloc[0])
    if confirm_star is not None:
        vals = confirm_star({'Rstar': Rstar, 'Mstar': Mstar, 'noise_tess': noise_tess, 'noise_plato': noise_plato})
        Rstar, Mstar, noise_tess, noise_plato = vals['Rstar'], vals['Mstar'], vals['noise_tess'],vals['noise_plato']
    if tess:
        sensitivity=compute_sensitivity_tess(pic,Rstar,Mstar,RA,Dec,n_planets,noise_tess,window)
        sensitivity=bin_sensitivity(sensitivity)
        if save_figure:
            plot_sensitivity(sensitivity,pic,'tess',t_obs,output_folder,added_planets,solar_system)
        if save_table:
            sensitivity.to_csv(output_folder+f'/{pic}_sensitivity_table_tess.csv',index=False)
    if plato:
        if binned:
            plato_cadence=600
        else:
            plato_cadence=25
        sensitivity=compute_sensitivity_plato(Rstar,Mstar,n_planets,noise_plato,t_obs,plato_cadence,window)
        sensitivity=bin_sensitivity(sensitivity)
        if save_figure:
            plot_sensitivity(sensitivity,pic,f'plato_{t_obs}quarters',t_obs,output_folder,added_planets,solar_system)
        if save_table:
            sensitivity.to_csv(output_folder+f'/{pic}_sensitivity_table_plato_{t_obs}quarters.csv',index=False)
    if tess_plato:
        if binned:
            plato_cadence=600
        else:
            plato_cadence=25
        sensitivity=compute_sensitivity_tess_plato(pic,Rstar,Mstar,RA,Dec,n_planets,noise_tess,noise_plato,plato_cadence,t_obs,window)
        sensitivity=bin_sensitivity(sensitivity)
        if save_figure:
            plot_sensitivity(sensitivity,pic,f'tess_plato_{t_obs}quarters',t_obs,output_folder,added_planets,solar_system)
        if save_table:
            sensitivity.to_csv(output_folder+f'/{pic}_sensitivity_table_tess_plato_{t_obs}quarters.csv',index=False)

def init_worker(df):
    global df_global
    df_global = df

def bin_yields(output_folder, filename,n_transits, radius_bins, period_bins):
    files = Path(output_folder).glob(f"{filename}_*.csv")
    tables = [pd.read_csv(f) for f in files]
    tables = [t[t['detection']==1] for t in tables]
    tables = [t[t['N_OBS']>=n_transits] for t in tables]
    headers=['period_low','period_up','radius_low','radius_up','n_planets','n_planets_error']
    yields=pd.DataFrame(columns = headers)
    for i in range(0,len(period_bins)-1) :
        for j in range(0,len(radius_bins)-1):
            planets=[]
            for t in tables:
                period_low=period_bins[i]
                period_up=period_bins[i+1]
                radius_low=radius_bins[j]
                radius_up=radius_bins[j+1]
                sample=t[(t['Per']>period_low)&(t['Per']<=period_up)&(t['Rp']>radius_low)&(t['Rp']<=radius_up)]
                planets.append(len(sample))
            added_row=pd.DataFrame([{'period_low':period_low,'period_up':period_up,'radius_low':radius_low,'radius_up':radius_up,'n_planets':np.mean(planets),'n_planets_error':np.std(planets)}])
            yields = pd.concat([yields, added_row])
    return yields

def plot_yields(yields, output_folder, filename):
    fig, ax = plt.subplots(figsize=(5, 5))
    norm = Normalize(vmin=0,vmax=500)
    cmap = plt.cm.magma_r
    for _, row in yields.iterrows():
        rect = Rectangle((row["period_low"], row["radius_low"]),row["period_up"] - row["period_low"],row["radius_up"] - row["radius_low"],facecolor=cmap(norm(row["n_planets"])),edgecolor="black",linewidth=0.8,)
        ax.add_patch(rect)
    for _, row in yields.iterrows():
        x = np.sqrt(row.period_low * row.period_up)  
        y = np.sqrt(row.radius_low * row.radius_up)
        rgba = cmap(norm(row["n_planets"]))
        r, g, b, _ = rgba
        luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
        text_color = "white" if luminance < 0.5 else "black"
        ax.text(x, y,rf"{row['n_planets']:.0f}"+"\n"+rf"$\pm${row['n_planets_error']:.0f}", ha="center", va="center",fontsize=6,color=text_color)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Period (days)")
    ax.set_ylabel(r"Radius ($R_\oplus$)")
    ax.set_xlim(yields["period_low"].min(), yields["period_up"].max())
    ax.set_ylim(yields["radius_low"].min(), yields["radius_up"].max())
    plt.savefig(output_folder+f'/{filename}_grid.pdf',bbox_inches='tight')
    plt.close()

def print_yields(output_folder, filename):
    yield_tables = Path(output_folder).glob(f"{filename}*.csv")
    yield_tables = [pd.read_csv(f) for f in yield_tables]
    print(len(yield_tables))
    yield_tables = [t[t['detection']==1] for t in yield_tables]
    yield_tables = [t[t['N_OBS']>=3] for t in yield_tables]
    lengths = [len(t) for t in yield_tables]
    mean_length = np.mean(lengths)
    std_length = np.std(lengths)
    print("Total Planets")
    print("Mean length:", mean_length)
    print("Std length:", std_length)
    long_period= [t[t['Per']>=100] for t in yield_tables]
    lengths = [len(t) for t in long_period]
    mean_length = np.mean(lengths)
    std_length = np.std(lengths)
    print("Above 100 days")
    print("Mean length:", mean_length)
    print("Std length:", std_length)
    small_radius = [t[t['Rp']<=1] for t in yield_tables]
    lengths = [len(t) for t in small_radius]
    mean_length = np.mean(lengths)
    std_length = np.std(lengths)
    print('Below 1 REarth')
    print("Mean length:", mean_length)
    print("Std length:", std_length)

def compute_yields_all(args):
    number, seed, output_folder, t_obs = args
    rng = np.random.default_rng(seed)
    headers=['PIC', 'Npl', 'Rs', 'Ms', 'Teff', 'Vmag', 'Rp', 'Per', 'ecc', 'omega', 'cos_i', 'sma', 'b', 'S/N','N_OBS','p_det','detection']
    results_2yrs=pd.DataFrame(columns = headers)
    results_4yrs=pd.DataFrame(columns = headers)
    results_8yrs=pd.DataFrame(columns = headers)
    results_2yrs_tess=pd.DataFrame(columns = headers)
    results_tess=pd.DataFrame(columns = headers)
    cadence=600 #in sec
    timestamps_2yrs=create_timestamps_plato(8,cadence)
    timestamps_4yrs=create_timestamps_plato(16,cadence)
    timestamps_8yrs=create_timestamps_plato(32,cadence)
    for index, row in tqdm(df_global.iterrows(), total=len(df_global)):
        try:
            ms=row['Mass']
            rs=row['Radius']
            teff=row['Teff']
            spectral_type=assign_type(row['Teff'])
            if spectral_type=='K':
                random_number = rng.poisson(lam=5.65) 
                selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
            elif spectral_type=='G':
                random_number =rng.poisson(lam=5.65) 
                selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
            elif spectral_type=='F':
                random_number = rng.poisson(lam=5.65) 
                selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
            elif spectral_type=='M':
                random_number = rng.poisson(lam=5.87) 
                selected_row = occ_m.sample(n=1, weights="M_prob")
            else:
                continue
            count=0
            while count<random_number:
                # if spectral_type=='K':
                #     selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
                # elif spectral_type=='G':
                #     selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
                # elif spectral_type=='F':
                #     selected_row = occ_fgk.sample(n=1, weights="FGK_prob")
                # elif spectral_type=='M':
                #     selected_row = occ_m.sample(n=1, weights="M_prob")
                per=np.exp(rng.uniform(low=np.log(selected_row['period_low']), high=np.log(selected_row['period_up'])))
                rad=np.exp(rng.uniform(low=np.log(selected_row['radius_low']), high=np.log(selected_row['radius_up'])))
                ecc=rng.beta(a=1.03, b=13.6)
                omega=rng.uniform(low=-np.pi, high=np.pi)
                cos_incl=rng.uniform(low=0, high=1)
                sma=semi_major_axis(per, ms)
                b=impact_par(sma,cos_incl,rs,ecc, omega)
                count+=1
                if b<1:

                    depth=compute_depth(rad, rs)
                    dur=compute_duration(ms, per, rs, np.sqrt(depth/1e6), b)
                    noise, transits=count_covered_transits(timestamps_2yrs,dur,cadence,per,depth,0.8,row['BOLrandomSysNSRNCAM_T'], seed,tess=False)
                    if transits>36:
                        gamma_row=gamma[gamma['N']==37]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    elif transits<1:
                        p_det=0
                    else:
                        gamma_row=gamma[gamma['N']==transits]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    trial = rng.binomial(n=1,p=p_det,size=1)[0]
                    added_row=pd.DataFrame([{'PIC': row['PICid'], 'Npl': random_number, 'Rs': row['Radius'], 'Ms': row['Mass'], 'Teff': row['Teff'], 'Vmag':row['VmagCalculated'], 'Rp': rad[0], 'Per': per[0], 'ecc': ecc, 'omega': omega, 'cos_i': cos_incl, 'sma': sma[0], 'b': b[0], 'S/N': noise,'N_OBS': transits,'p_det': p_det, 'detection': trial}])
                    results_2yrs= pd.concat([results_2yrs, added_row])

                    noise, transits=count_covered_transits(timestamps_4yrs,dur,cadence,per,depth,0.8,row['BOLrandomSysNSRNCAM_T'], seed,tess=False)
                    if transits>36:
                        gamma_row=gamma[gamma['N']==37]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    elif transits<1:
                        p_det=0
                    else:
                        gamma_row=gamma[gamma['N']==transits]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    trial = rng.binomial(n=1,p=p_det,size=1)[0]
                    added_row=pd.DataFrame([{'PIC': row['PICid'], 'Npl': random_number, 'Rs': row['Radius'], 'Ms': row['Mass'], 'Teff': row['Teff'], 'Vmag':row['VmagCalculated'], 'Rp': rad[0], 'Per': per[0], 'ecc': ecc, 'omega': omega, 'cos_i': cos_incl, 'sma': sma[0], 'b': b[0], 'S/N': noise,'N_OBS': transits,'p_det': p_det, 'detection': trial}])
                    results_4yrs= pd.concat([results_4yrs, added_row])

                    noise, transits=count_covered_transits(timestamps_8yrs,dur,cadence,per,depth,0.8,row['BOLrandomSysNSRNCAM_T'], seed,tess=False)
                    if transits>36:
                        gamma_row=gamma[gamma['N']==37]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    elif transits<1:
                        p_det=0
                    else:
                        gamma_row=gamma[gamma['N']==transits]
                        p_det=gamma_prob_det(noise, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    trial = rng.binomial(n=1,p=p_det,size=1)[0]
                    added_row=pd.DataFrame([{'PIC': row['PICid'], 'Npl': random_number, 'Rs': row['Radius'], 'Ms': row['Mass'], 'Teff': row['Teff'], 'Vmag':row['VmagCalculated'], 'Rp': rad[0], 'Per': per[0], 'ecc': ecc, 'omega': omega, 'cos_i': cos_incl, 'sma': sma[0], 'b': b[0], 'S/N': noise,'N_OBS': transits,'p_det': p_det, 'detection': trial}])
                    results_8yrs= pd.concat([results_8yrs, added_row])

                    result=tess_stars2px_function_entry(row['PICid'], np.float64(row['RAdeg']),np.float64(row['DEdeg']))
                    sectors = np.asarray(result[3])
                    cameras = np.asarray(result[4])
                    ccds    = np.asarray(result[5])
                    mask_pm  = sectors < 27
                    mask_em1 = (sectors > 26) & (sectors < 56)
                    mask_em2 = sectors > 55
                    sectors_pm,  cameras_pm,  ccds_pm  = sectors[mask_pm],  cameras[mask_pm],  ccds[mask_pm]
                    sectors_em1, cameras_em1, ccds_em1 = sectors[mask_em1], cameras[mask_em1], ccds[mask_em1]
                    sectors_em2, cameras_em2, ccds_em2 = sectors[mask_em2], cameras[mask_em2], ccds[mask_em2]
                    timestamps_pm  = get_timestamps_tess(sectors_pm,  cameras_pm,  ccds_pm)
                    timestamps_em1 = get_timestamps_tess(sectors_em1, cameras_em1, ccds_em1)
                    timestamps_em2 = get_timestamps_tess(sectors_em2, cameras_em2, ccds_em2)
                    TMag=np.float64(row['Tmag'])
                    noise_tess=(21.121312392413166+81.57503097889561*10**(0.2*(TMag-10))+31.121851580952583*10**(0.4*(TMag-10)))*np.sqrt(2)
                    if len(timestamps_pm)==0:
                        snr_pm, transits_pm=0,0
                    else:
                        snr_pm, transits_pm=count_covered_transits(timestamps_pm,dur,1800,per,depth,0.8,noise_tess,seed,tess=True)
                    if len(timestamps_em1)==0:
                        snr_em1, transits_em1=0,0
                    else:
                        snr_em1, transits_em1=count_covered_transits(timestamps_em1,dur,600,per,depth,0.8,noise_tess,seed,tess=True)
                    if len(timestamps_em2)==0:
                        snr_em2, transits_em2=0,0
                    else:
                        snr_em2, transits_em2=count_covered_transits(timestamps_em2,dur,200,per,depth,0.8,noise_tess,seed,tess=True)
                    snr_plato, transits_plato=count_covered_transits(timestamps_2yrs,dur,600,per,depth,0.8,row['BOLrandomSysNSRNCAM_T'],seed,tess=False)
                    transits=transits_pm+transits_em1+transits_em2+transits_plato
                    snr=np.sqrt(snr_pm**2+snr_em1**2+snr_em2**2+snr_plato**2)
                    if transits>36:
                        gamma_row=gamma[gamma['N']==37]
                        p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    elif transits<1:
                        p_det=0
                    else:
                        gamma_row=gamma[gamma['N']==transits]
                        p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    trial = rng.binomial(n=1,p=p_det,size=1)[0]
                    added_row=pd.DataFrame([{'PIC': row['PICid'], 'Npl': random_number, 'Rs': row['Radius'], 'Ms': row['Mass'], 'Teff': row['Teff'], 'Vmag':row['VmagCalculated'], 'Rp': rad[0], 'Per': per[0], 'ecc': ecc, 'omega': omega, 'cos_i': cos_incl, 'sma': sma[0], 'b': b[0], 'S/N': noise,'N_OBS': transits,'p_det': p_det, 'detection': trial}])
                    results_2yrs_tess= pd.concat([results_2yrs_tess, added_row])

                    transits=transits_pm+transits_em1+transits_em2
                    snr=np.sqrt(snr_pm**2+snr_em1**2+snr_em2**2)
                    if transits>36:
                        gamma_row=gamma[gamma['N']==37]
                        p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    elif transits<1:
                        p_det=0
                    else:
                        gamma_row=gamma[gamma['N']==transits]
                        p_det=gamma_prob_det(snr, gamma_row['alpha'], gamma_row['beta'], gamma_row['c'])
                    trial = rng.binomial(n=1,p=p_det,size=1)[0]
                    added_row=pd.DataFrame([{'PIC': row['PICid'], 'Npl': random_number, 'Rs': row['Radius'], 'Ms': row['Mass'], 'Teff': row['Teff'], 'Vmag':row['VmagCalculated'], 'Rp': rad[0], 'Per': per[0], 'ecc': ecc, 'omega': omega, 'cos_i': cos_incl, 'sma': sma[0], 'b': b[0], 'S/N': noise,'N_OBS': transits,'p_det': p_det, 'detection': trial}])
                    results_tess= pd.concat([results_tess, added_row])
        except Exception as e:
            print(e)
            print(len(timestamps_pm),len(timestamps_em1),len(timestamps_em2))
            continue
    results_2yrs.to_csv(output_folder+f'/yield_plato_2yrs_{number}.csv', index=False)
    results_4yrs.to_csv(output_folder+f'/yield_plato_4yrs_{number}.csv', index=False)
    results_8yrs.to_csv(output_folder+f'/yield_plato_8yrs_{number}.csv', index=False)
    results_2yrs_tess.to_csv(output_folder+f'/yield_plato_tess_{number}.csv', index=False)
    results_tess.to_csv(output_folder+f'/yield_tess_{number}.csv', index=False)
    

def yield_main(n_sim, output_folder, df, t_obs):
    init_worker(df)
    n_processes = n_sim
    seed_sequence = np.random.SeedSequence()
    seeds = seed_sequence.spawn(n_processes)
    argslist = [(i, seeds[i], output_folder,t_obs) for i in range(n_processes)]
    with Pool(processes=n_processes,initializer=init_worker,initargs=(df,)) as pool:
        res = list(tqdm(pool.imap_unordered(compute_yields_all, argslist),total=len(argslist)))
    yields=bin_yields(output_folder, 'yield_plato_2yrs', 3, radius_bins, period_bins)
    print_yields(output_folder,'yield_plato_2yrs')
    plot_yields(yields, output_folder,'yield_plato_2yrs')

    yields=bin_yields(output_folder, 'yield_plato_4yrs', 3, radius_bins, period_bins)
    print_yields(output_folder,'yield_plato_4yrs')
    plot_yields(yields, output_folder,'yield_plato_4yrs')

    yields=bin_yields(output_folder, 'yield_plato_8yrs', 3, radius_bins, period_bins)
    print_yields(output_folder,'yield_plato_8yrs')
    plot_yields(yields, output_folder,'yield_plato_8yrs')

    yields=bin_yields(output_folder, 'yield_plato_tess', 3, radius_bins, period_bins)
    print_yields(output_folder,'yield_plato_tess')
    plot_yields(yields, output_folder,'yield_plato_tess')

    yields=bin_yields(output_folder, 'yield_tess', 3, radius_bins, period_bins)
    print_yields(output_folder,'yield_tess')
    plot_yields(yields, output_folder,'yield_tess')
