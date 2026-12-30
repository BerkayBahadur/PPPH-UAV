# PPPH-UAV

**PPPH-UAV: An open-source software to process raw GNSS data obtained from Unmanned Aerial Vehicles for generating photogrammetric products**

**Current version: v2.0.0** · [Releases](https://github.com/BerkayBahadur/PPPH-UAV/releases) · [Changelog](CHANGELOG.md) · [How to cite](#-citation)

PPPH-UAV is a MATLAB-based open-source tool designed for high-precision processing of raw GNSS data collected by UAVs. It processes the observations with multi-GNSS Precise Point Positioning with ambiguity resolution (PPP-AR) in static or kinematic mode and provides the coordinates of the camera at each image exposure.

## 🏷️ Versions

| Version | Description |
| --- | --- |
| [v2.0.0](https://github.com/BerkayBahadur/PPPH-UAV/releases/tag/v2.0.0) | Current version. New signal selection, preprocessing, filter, ambiguity resolution and user interface. |
| [v1.0.0](https://github.com/BerkayBahadur/PPPH-UAV/releases/tag/v1.0.0) | The software as published in *GPS Solutions* (Bahadur et al. 2026). This version is frozen and will not be changed. |

To reproduce the results of the paper, use **v1.0.0**. Later versions may give different results for the same data. All changes are listed in [CHANGELOG.md](CHANGELOG.md).

## ✨ Features

- Static and kinematic PPP with ambiguity resolution (single-differenced wide-lane and narrow-lane, LAMBDA method, partial fixing, fix-and-hold)
- GPS, GLONASS (float ambiguities), Galileo and BeiDou, with automatic signal selection (`1.DataHandling/signal_config.m`) and observable-specific biases
- Robust Kalman filter (IGG III), forward-backward smoothing and a two-rate filter for high-rate kinematic data
- Cycle-slip detection and repair, and half-cycle handling for low-cost receivers
- Models: satellite and receiver antenna corrections (PCO and PCV), phase wind-up, GPT3/VMF3 troposphere, solid Earth tide, and optionally ocean tide loading and tropospheric gradients
- A-priori position from the code observations
- UAV module: interpolation of the trajectory to the camera events, receiver clock correction of the time tags, lever arm correction and accuracy of every camera position

## ⚙️ Requirements

- MATLAB R2023a or newer
- No MATLAB toolboxes and no third-party packages are needed

## 📥 Input and Output

| Input | Format |
| --- | --- |
| GNSS observations | RINEX 3.xx, dual-frequency code and phase (and Doppler) |
| Precise orbits | SP3 |
| Precise clocks | CLK |
| Satellite biases | Bias-SINEX (OSB), from the same analysis center as the orbits and clocks |
| Antenna corrections | ANTEX, in the reference frame of the products |
| Image metafile | CSV with the columns `image_name, gps_timestamp, gps_week, yaw, pitch, roll` |
| User antenna file (optional) | ANTEX, for receiver antennas missing from the IGS file |
| Ocean tide loading (optional) | BLQ |

The lever arm between the GNSS antenna and the camera is given in the body frame (forward, right, down).

| Output | Content |
| --- | --- |
| `output.txt` | One line per image: image name, longitude (°), latitude (°), ellipsoidal height (m), three columns set to zero, horizontal accuracy (m), vertical accuracy (m) |
| `*.pos` | Solution of every epoch: time, X, Y, Z, latitude, longitude, height, standard deviations, fixed/float flag, number of satellites |

The coordinates are in the reference frame of the products at the epoch of the flight. Images outside the time span of the trajectory are not written to `output.txt`.

The accuracy columns are the formal standard deviations of the filter multiplied by `options.UAVAccScale`. The default factors were derived from the example flight.

## 📊 Example Dataset

Due to GitHub's file size limitations, the GNSS data and products of the example are hosted on **Zenodo**.

**Download the dataset here:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25633709.svg)](https://doi.org/10.5281/zenodo.25633709)

The required files and the expected result are listed in [6.Example/README.md](6.Example/README.md).

## 🚀 Quick Start

1. Download the source code of the version you want to use from the [Releases](https://github.com/BerkayBahadur/PPPH-UAV/releases) page and unzip it.
2. Download the example dataset and place the extracted files into the `6.Example` directory.
3. In MATLAB, go to the main folder of PPPH-UAV and start the graphical user interface:
   ```matlab
   PPPH_UAV
   ```
   Select the input files, enter the lever arm in the *UAV camera positions* tab and press **RUN**.
4. Alternatively, run `6.Example/proc_example.m`. It processes the example from the raw observations to the camera input file of the photogrammetric software.

Both ways write `output.txt` into the folder of the example by default, so the file supplied with the example is overwritten.

### Processing with a script

```matlab
addpath(genpath('PPPH-UAV'))                 % main folder of PPPH-UAV
files.rnx = 'obs.rnx';  files.sp3 = 'orb.sp3';  files.clk = 'clk.clk';
files.osb = 'bias.bia'; files.atx = 'igs20.atx';

options = default_options('kinematic');      % or 'static'
options.elvang = 10;                         % change what you need

[data,options] = datahandling(files,options);
data = preprocessing(data,options);
[xs,pks,kofs,ress,satno,fxpos,tfxl] = modelandfiltering(data,options);
sol = write_solution('result.pos',data,xs,pks,fxpos,tfxl,satno,options);
```

All options, their meaning and default values are listed in `1.DataHandling/default_options.m` (`help default_options`). Options that are not set are completed with their defaults.

### Graphical user interface

The tabs hold the files and general settings, the models, the filter and weights, the ambiguity resolution and the UAV camera module. Every other option can be edited in the *Advanced* tab. Configurations are saved to and loaded from `.mat` files, which also allows scripted use:

```matlab
app = PPPH_UAV;  app.loadConfig('ppph_config.mat');  app.process();
```

Configurations saved with v1.0.0 cannot be loaded.

## 📌 Limitations

- One observation day per run: observations and products must belong to the same day.
- RINEX 3 observation files only.
- GLONASS ambiguities are kept float.
- Ambiguity resolution needs phase biases that are consistent with the orbits and clocks. Satellites without biases are used in the float solution only.

## 📁 Folder Structure

| Folder | Content |
| --- | --- |
| Main folder | `PPPH_UAV.m`, the graphical user interface |
| `1.DataHandling` | Options, file readers and signal configuration |
| `2.PreProcessing` | Signal selection, satellite positions, a-priori position, cycle slips and outliers |
| `3.ModelFiltering` | Observation models, Kalman filter and ambiguity resolution |
| `4.Analysis` | Solution output, camera positions and coordinate tools |
| `5.Icons` | Icons of the interface |
| `6.Example` | Example script and data |

## 📜 Citation

If you use **any version** of PPPH-UAV in your research, please cite the following paper:

> Bahadur, B., Altuntas, C., Demirel, Y., Ocalan, T., Türk, T. (2026). **PPPH-UAV: an open-source software to process raw GNSS data obtained from unmanned aerial vehicles for generating photogrammetric products.** *GPS Solutions*, 30, 89. https://doi.org/10.1007/s10291-026-02051-7

**Please also state the version number of the software in the text of your article**, so that your results can be reproduced. For example:

> The GNSS data were processed using PPPH-UAV v2.0.0 (Bahadur et al. 2026).

```bibtex
@article{Bahadur2026PPPHUAV,
  author  = {Bahadur, Berkay and Altuntas, Cemali and Demirel, Yasin and Ocalan, Taylan and T{\"u}rk, Tar{\i}k},
  title   = {{PPPH-UAV}: an open-source software to process raw {GNSS} data obtained from unmanned aerial vehicles for generating photogrammetric products},
  journal = {GPS Solutions},
  year    = {2026},
  volume  = {30},
  number  = {2},
  pages   = {89},
  doi     = {10.1007/s10291-026-02051-7}
}
```

## 💰 Funding

This work was supported by the Scientific and Technological Research Council of Türkiye (Project Grant Number: TÜBİTAK 122Y125) and Sivas Cumhuriyet University (CÜBAP M855).

## 🙏 License and Third-Party Components

PPPH-UAV is distributed under the GNU General Public License, version 3 or later. See the [LICENSE](LICENSE) file.

- **GPT3** and **VMF3** (Landskron and Böhm 2018): the model data, i.e. the GPT3 5° grid (`gpt3_5.mat`) and the VMF3 coefficients (`vmf3_coef.mat`), are provided by the Department of Geodesy and Geoinformation, TU Wien (https://vmf.geo.tuwien.ac.at).
- The ambiguity resolution uses the **LAMBDA** method (Teunissen 1995; De Jonge and Tiberius 1996) with the search strategy of **MLAMBDA** (Chang et al. 2005).
