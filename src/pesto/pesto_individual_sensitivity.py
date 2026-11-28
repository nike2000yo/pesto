import io
import queue
import threading
import webbrowser
from contextlib import redirect_stdout
from functools import partial
from importlib.resources import files
from pathlib import Path
import numpy as np
import pandas as pd
import PySimpleGUI as sg
from pesto import pesto
import sys
from importlib.resources import files
yoshi_green = "#6CC24A"
deep_red = "#B01E1A"  

sg.theme('gray gray gray')

ICON = str(Path.cwd() / files("pesto").joinpath('../../logo.png'))
print(ICON, Path(ICON).exists()) 

CREDITS = "PLATO's Exoplanet Sensitivity Tool (PESTO), developed by Yoshi Nike Emilia Eschen" 
CONTACT_EMAIL = 'ynee2@cantab.ac.uk' 
PAPER_TITLE = 'Eschen et al. (submitted)'
PAPER_URL = 'https://ui.adsabs.harvard.edu/abs/2026arXiv261013686E/abstract'

METHODS = ['Transit', 'RV Only']
TABLE_HEADINGS = ['Period (d)', 'Radius (REarth)', 'Detection Method']
table_data = []


class UserCancelled(Exception):
    pass
 
 
def display_rows():
    return [['' if isinstance(v, float) and np.isnan(v) else v for v in row]
            for row in table_data]
 
 
def confirm_star_params(window, params):
    reply = queue.Queue()
    window.write_event_value('-CONFIRM-', (params, reply))
    result = reply.get()
    if result is None:
        raise UserCancelled()
    return result
 
 
def ask_star_params(params):
    dlg_layout = [
        [sg.Text('Check the stellar parameters, edit them if needed, then continue.')],
        [sg.Text('Stellar Radius (RSun)', s=26), sg.Input(params['Rstar'], key='Rstar', s=20)],
        [sg.Text('Stellar Mass (MSun)', s=26), sg.Input(params['Mstar'], key='Mstar', s=20)],
        [sg.Text('TESS Noise (ppm*h**-1/2)', s=26), sg.Input(params['noise_tess'], key='noise_tess', s=20)],
        [sg.Text('PLATO Noise (ppm*h**-1/2)', s=26), sg.Input(params['noise_plato'], key='noise_plato', s=20)],
        [sg.Button('Confirm', button_color=('black', yoshi_green)),
         sg.Button('Cancel', button_color='gray')],
    ]
    dlg = sg.Window('Confirm stellar parameters', dlg_layout, modal=True, finalize=True)
    result = None
    while True:
        ev, vals = dlg.read()
        if ev in (sg.WINDOW_CLOSED, 'Cancel'):
            break
        try:
            result = {k: np.float64(vals[k]) for k in ('Rstar', 'Mstar', 'noise_tess', 'noise_plato')}
            break
        except ValueError:
            sg.popup_error('All three values must be numbers.', modal=True)
    dlg.close()
    return result
 
 
def run_sensitivity(window, args):
    try:
        pesto.sens_main(*args, confirm_star=partial(confirm_star_params, window))
        window.write_event_value('-DONE-', None)
    except UserCancelled:
        window.write_event_value('-CANCELLED-', None)
    except Exception as e:
        window.write_event_value('-ERROR-', str(e))
 
planet_section = [
    [sg.Text('Radius may be left blank')],
    [sg.Table(values=display_rows(), headings=TABLE_HEADINGS, key='-TABLE-',
              auto_size_columns=False, col_widths=[15, 15, 15], num_rows=6,
              select_mode=sg.TABLE_SELECT_MODE_BROWSE)],
    [sg.Input(key='-IN_P-', s=15), sg.Input(key='-IN_R-', s=15),
     sg.Combo(METHODS, default_value=METHODS[0], readonly=True, key='-IN_METHOD-', s=15),
     sg.Button('Add Row'), sg.Button('Delete Selected')],
]
 
main_layout = [
    [sg.Text('PIC ID:', s=30), sg.Input(key='-PIC-', s=92)],
    [sg.Text('Select the Mission:', s=30),
        sg.Checkbox('TESS', default=False, key='-tess-', enable_events=True),
        sg.Checkbox('PLATO', default=False, key='-plato-', enable_events=True),
        sg.Checkbox('TESS + PLATO', default=False, key='-tess_plato-', enable_events=True)],

    [sg.pin(sg.Column([[sg.Text('PLATO Observing Time in Quarters', s=30), sg.Input(key='-t_obs-', default_text=8, s=60),sg.Checkbox('Bin PLATO Cadence to 10 min', default=True, key='-binned-')]], key='-T_OBS_ROW-', visible=False, pad=(0, 0)))],
    [sg.Text('Number of Injected Planets', s=30), sg.Input(key='-n_planets-', default_text=1000, s=92)],
    [sg.Text('Output Folder:', s=30), sg.Input(key='-OUT-', s=79), sg.FolderBrowse(s=10)],
 
    [sg.Button('Add Planet(s) Manually', key='-TOGGLE_PLANETS-'),
     sg.Text('', key='-PLANET_COUNT-', s=30)],
    [sg.pin(sg.Column(planet_section, key='-PLANET_SECTION-', visible=False))],
 
    [sg.Checkbox('Save Table(s)', default=True, key='-save_table-'),
     sg.Checkbox('Save Figure(s)', default=True, key='-save_figure-'),
     sg.Checkbox('Include Solar System Planets', default=False, key='-solar_system_planets-'),
     sg.Checkbox('Scale Noise to Transit Duration', default=False, key='-duration_scaled_noise-')],
    [sg.Exit(s=16, button_color=deep_red),
     sg.Button('Compute Sensitivity', button_color=('black', yoshi_green)),
     sg.ProgressBar(100, key="-PROGRESS-", size=(60, 20)),
     sg.Text('', key="-PERCENT-", s=30)],
]
 
done_layout = [
    [sg.Text('Done!', font=('Helvetica', 24))],
    [sg.Text('', key='-DONE_MSG-', s=60)],
    [sg.Button('Back to Main Window', key='-BACK-', button_color=('black', yoshi_green)),
     sg.Button('Close', key='-CLOSE-', button_color=deep_red)],
]
 
footer = [
    [sg.Text(CREDITS, font=('Helvetica', 8), text_color=deep_red),
     sg.Push(),
     sg.Text('Contact:', font=('Helvetica', 8), text_color=deep_red),
     sg.Text(CONTACT_EMAIL, key='-EMAIL-', font=('Helvetica', 8, 'underline'), enable_events=True)],
    [sg.Text('Papers:', font=('Helvetica', 8), text_color=deep_red),
     sg.Text(PAPER_TITLE1, key='-PAPER1-', font=('Helvetica', 8, 'underline'), enable_events=True),sg.Text(PAPER_TITLE2, key='-PAPER2-', font=('Helvetica', 8, 'underline'), enable_events=True),],
]
 
layout = [[sg.pin(sg.Column(main_layout, key='-MAIN-')),
           sg.pin(sg.Column(done_layout, key='-DONE-', visible=False))],
          [sg.HorizontalSeparator()],
          *footer]

window = sg.Window("PLATO's Exoplanet Sensitivity Tool", layout, finalize=True)
if sys.platform == "darwin":
    try:
        from AppKit import NSApplication, NSImage
        img = NSImage.alloc().initByReferencingFile_(ICON)
        print("NSImage valid:", img is not None and img.isValid())
        NSApplication.sharedApplication().setApplicationIconImage_(img)
    except Exception as e:
        print("Dock icon failed:", repr(e))

window['-EMAIL-'].set_cursor(cursor='hand')
window['-PAPER1-'].set_cursor(cursor='hand')
window['-PAPER2-'].set_cursor(cursor='hand')
 
planets_visible = False
running = False
 
while True:
    event, values = window.read()
    if event in (sg.WINDOW_CLOSED, 'Exit', '-CLOSE-'):
        break

    elif event in ('-tess-', '-plato-', '-tess_plato-'):
        show_t_obs = values['-plato-'] or values['-tess_plato-']
        window['-T_OBS_ROW-'].update(visible=show_t_obs)
 
    if event == '-TOGGLE_PLANETS-':
        planets_visible = not planets_visible
        window['-PLANET_SECTION-'].update(visible=planets_visible)
        window['-TOGGLE_PLANETS-'].update('Hide Added Planets' if planets_visible
                                          else 'Add Planet(s) Manually')
 
    elif event == 'Add Row':
        try:
            period = float(values['-IN_P-'])
            radius_text = values['-IN_R-'].strip()
            radius = float(radius_text) if radius_text else np.nan 
        except ValueError:
            sg.popup_error('Period is required and must be numbers.\n'
                           'Radius must be a number or left blank.')
            continue
        table_data.append([period, radius, values['-IN_METHOD-']])
        window['-TABLE-'].update(values=display_rows())
        window['-PLANET_COUNT-'].update(f'{len(table_data)}  planet(s) added')
        for k in ('-IN_P-', '-IN_R-'):
            window[k].update('')
 
    elif event == 'Delete Selected':
        for idx in sorted(values['-TABLE-'], reverse=True):
            table_data.pop(idx)
        window['-TABLE-'].update(values=display_rows())
        window['-PLANET_COUNT-'].update(f'{len(table_data)}  planet(s) added'
                                        if table_data else '')
 
    elif event == 'Compute Sensitivity':
        if running:
            continue
        df = pd.read_csv(files("pesto").joinpath("tables/tpic_lops2.csv"))
        folder = Path(values['-OUT-'])
        folder.mkdir(parents=True, exist_ok=True)
 
        added_planets = pd.DataFrame(table_data, columns=TABLE_HEADINGS)
        added_planets['Radius (REarth)'] = added_planets['Radius (REarth)'].astype(float)
 
        args = (values['-OUT-'],
                df,
                np.int64(values['-PIC-']),
                values['-tess-'],
                values['-plato-'],
                values['-tess_plato-'],
                np.int64(values['-n_planets-']),
                np.int64(values['-t_obs-']),
                values['-binned-'],
                added_planets,
                values['-save_figure-'],
                values['-save_table-'],
                values['-solar_system_planets-'],
                window,
                values['-duration_scaled_noise-'])
 
        running = True
        window['Compute Sensitivity'].update(disabled=True)
        threading.Thread(target=run_sensitivity, args=(window, args), daemon=False).start()
 
    elif event == "-PROGRESS-":
        percent = values["-PROGRESS-"]
        window["-PROGRESS-"].update(percent)
        window["-PERCENT-"].update(f"{percent}%")
 
    elif event == '-CONFIRM-':
        params, reply = values['-CONFIRM-']
        reply.put(ask_star_params(params))
 
    elif event == '-CANCELLED-':
        running = False
        window['Compute Sensitivity'].update(disabled=False)
        window['-PROGRESS-'].update(0)
        window['-PERCENT-'].update('')
 
    elif event == '-DONE-':
        running = False
        window['-DONE_MSG-'].update(f"Results are in: {values['-OUT-']}")
        window['-MAIN-'].update(visible=False)
        window['-DONE-'].update(visible=True)
 
    elif event == '-ERROR-':
        running = False
        window['Compute Sensitivity'].update(disabled=False)
        sg.popup_error(f"Computation failed:\n{values['-ERROR-']}")
 
    elif event == '-BACK-':
        window['-DONE-'].update(visible=False)
        window['-MAIN-'].update(visible=True)
        window['Compute Sensitivity'].update(disabled=False)
        window['-PROGRESS-'].update(0)
        window['-PERCENT-'].update('')
 
    elif event == '-EMAIL-':
        webbrowser.open(f'mailto:{CONTACT_EMAIL}?subject=PLATO Sensitivity Tool')
 
    elif event == '-PAPER-':
        webbrowser.open(PAPER_URL)
 
window.close()
