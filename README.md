<p align="left">
  <img src="logo.png" alt="PESTO logo" width="250">
</p>

# PLATO's Exoplanet Sensitivity Tool (PESTO)

PESTO has two functions. 
1. Compute the Sensitivity of Individual Targets
2. Computing Yields

In this version the sensitivities and yields can be computed for TESS and PLATO as well as the combination of the two missions. This can also include Kepler. However, as the Northern PIC is not publicly available, this code is not public either but can be shared upon request.

## Installation
To install follow:

```
git clone git@github.com:nike2000yo/pesto.git
cd pesto
pip install -e .
```

After pip installing PESTO, download the PIC and save as tPIC_lops2.csv into the src/pesto/tables/ folder.

## Individual Sensitivity Maps
To create a sensitivity map for an individual target, run PESTO with 
```
python -m pesto.pesto_individual_sensitivity
```

This will open a GUI. Here you can first add the PIC ID of your target. You can select for which mission (TESS, PLATO or TESS+PLATO), you want to compute the sensitivities for. If you select either option that contains PLATO, you will be asked to specify the observing time in quarters (2 years = 8 quarters, 4 years = 16 quarters, 8 years = 32 quarters etc.). To speed up the computation, you can bin the PLATO data to 10 minutes instead of 25s. For TESS it will automatically use the available sectors. Next, enter the number of injected planets (I recommend 1000 or more) and the observing time to simulate in quarters and specify the folder where your results will be saved.   
PESTO also provides the option to add planets/planet candidates manually. For this you can click on ```Add Planets Manually```, which will open a table where you can enter the period and radius of transiting planets which will be shown as stars on your sensitivity map, or the periods for RV only planets which will be shown as vertical lines on your sensitivity map.
Finally, You can tick whether you want the table and plot saved, and whether the Solar System planets should be shown for reference on the plot.
After clicking ```Compute Sensitivity``` a window will open, asking you to confirm your stellar parameters (radius, mass and noise). These are taken from the PIC and the noise for TESS is computed as described in Section B in Eschen et al. (submitted) If you want to change any of these parameters you can do so in this window, before you confirm. After confirming, PESTO will run, showing its progress for each mission individually, i.e. if you select TESS, PLATO and TESS+PLATO, the progress bar will go from 0-100 three times.


## Computing Yields
The yield computation with PESTO is fully run through the terminal. To compute yields with PESTO, run 
```
python -m pesto.pesto_yields_term
```
This will ask you to enter the path and file to the PIC or sub-sample of which you want to create yields for. It will then ask how many simulations (and with this how many cores are used) you will want to run. As the planets are drawn from distributions, multiple simulations allow the code to compute the uncertainties on the yields. Finally it will ask you where your outputs should be saved, where you can enter any folder you prefer. If the folder does not exists, it will create it during the run.

## Citing PESTO
When using PESTO, please cite [Eschen et al. (submitted)](https://ui.adsabs.harvard.edu/abs/2026arXiv261013686E/abstract).
If you show planets manually on your sensitivity maps please add a citation to [Eschen et al. 2026](https://ui.adsabs.harvard.edu/abs/2026MNRAS.549ag952E/abstract).

For any questions and feedback, please contact ynee2@cantab.ac.uk
