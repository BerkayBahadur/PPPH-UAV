# PPPH-UAV

**PPPH-UAV: An open-source software to process raw GNSS data obtained from Unmanned Aerial Vehicles for generating photogrammetric products**

**Current version: v1.0.0** · [Releases](https://github.com/BerkayBahadur/PPPH-UAV/releases) · [Changelog](CHANGELOG.md) · [How to cite](#-citation)

PPPH-UAV is a MATLAB-based open-source tool designed for high-precision processing of raw GNSS data collected by UAVs. It processes the observations with Precise Point Positioning (PPP) and provides the coordinates of the camera at each image exposure.

## 🏷️ Versions

| Version | Description |
| --- | --- |
| [v1.0.0](https://github.com/BerkayBahadur/PPPH-UAV/releases/tag/v1.0.0) | The software as published in *GPS Solutions* (Bahadur et al. 2026). This version is frozen and will not be changed. |

To reproduce the results of the paper, use **v1.0.0**. Later versions may give different results for the same data. All changes are listed in [CHANGELOG.md](CHANGELOG.md).

## ⚙️ Requirements

- MATLAB (the graphical user interface was saved with R2023a)
- Statistics and Machine Learning Toolbox (`normcdf` is called by the LAMBDA routines)

## 📥 Input and Output

| Input | Format |
| --- | --- |
| GNSS observations | RINEX 3.xx |
| Precise orbits | SP3 |
| Precise clocks | CLK |
| Satellite biases | Bias-SINEX (OSB) |
| Antenna corrections | ANTEX |
| Image metafile | CSV with the columns `image_name, gps_timestamp, gps_week, yaw, pitch, roll` |

The lever arm between the GNSS receiver and the camera is entered in the graphical user interface.

The output file `output.txt` contains one line per image: image name, longitude (°), latitude (°), ellipsoidal height (m), followed by three columns set to zero.

## 📊 Example Dataset

Due to GitHub's file size limitations, the complete example dataset (RINEX, SP3, CLK, OSB, ATX) is hosted on **Zenodo**.

**Download the dataset here:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18981904.svg)](https://doi.org/10.5281/zenodo.18981904)

## 🚀 Quick Start

1. Download the source code of the version you want to use from the [Releases](https://github.com/BerkayBahadur/PPPH-UAV/releases) page and unzip it.
2. Download the example dataset from [Zenodo](https://doi.org/10.5281/zenodo.18981904) and place the extracted files into the `6.Example` directory.
3. In MATLAB, go to the main folder of PPPH-UAV and add it to the path:
   ```matlab
   addpath(genpath(pwd))
   ```
4. Start the graphical user interface, select the input files and press **RUN**:
   ```matlab
   PPPH_UAV
   ```
   `output.txt` is written to the current MATLAB folder.
5. Alternatively, go to `6.Example` and run `proc_example.m` to process the example data without the interface. The results are kept in the MATLAB workspace.

`6.Example/output.txt` is the output supplied with the example. Do not run the interface inside `6.Example`, because this file would be overwritten.

## 📜 Citation

If you use **any version** of PPPH-UAV in your research, please cite the following paper:

> Bahadur, B., Altuntas, C., Demirel, Y., Ocalan, T., Türk, T. (2026). **PPPH-UAV: an open-source software to process raw GNSS data obtained from unmanned aerial vehicles for generating photogrammetric products.** *GPS Solutions*, 30, 89. https://doi.org/10.1007/s10291-026-02051-7

**Please also state the version number of the software in the text of your article**, so that your results can be reproduced. For example:

> The GNSS data were processed using PPPH-UAV v1.0.0 (Bahadur et al. 2026).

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

## 🙏 Third-Party Components

PPPH-UAV uses the following third-party routines, which remain subject to the terms of their own authors:

- **LAMBDA 3.0** and **Ps-LAMBDA**: Delft University of Technology and Curtin University
- **GPT3** and **VMF3** routines: Department of Geodesy and Geoinformation, TU Wien
