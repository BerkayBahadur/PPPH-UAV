# 📂 6. Example Dataset (PPPH-UAV)

This directory holds the example of PPPH-UAV: a fixed-wing UAV flight of about 1 hour on 5 November 2022 (u-blox F9P, 5 Hz) with 1770 images. The script `proc_example.m` processes it from the raw observations to the camera input file of the photogrammetric software.

This description is valid for v2.0.0. For v1.0.0, see the README of [that version](https://github.com/BerkayBahadur/PPPH-UAV/tree/v1.0.0/6.Example) and its own [dataset](https://doi.org/10.5281/zenodo.18981904).

### 📄 Files

| File | Content | In the repository |
| --- | --- | --- |
| `proc_example.m` | Processing script | yes |
| `input_example.csv` | Image metafile: image name, GPS time, GPS week, yaw, pitch, roll | yes |
| `output.txt` | Camera positions computed by v2.0.0 (IGS14) | yes |
| `FLY_0098_RX1RII_PayloadTagging_PPPH-UAV_final.csv` | Pix4D camera input from PPPH-UAV (TUREF) | yes |
| `FLY_0098_RX1RII_PayloadTagging_RTKLIB_final.csv` | Pix4D camera input from an RTKLIB PPK solution of the same flight (TUREF) | yes |
| `FLY_0098.obs` | Observation data (RINEX 3) | no |
| `WUM0MGXRAP_20223090000_01D_05M_ORB.SP3` | Orbit products | no |
| `WUM0MGXRAP_20223090000_01D_30S_CLK.CLK` | Clock products | no |
| `WUM0MGXRAP_20223090000_01D_01D_OSB.BIA` | Bias products | no |
| `igs14.atx` | Antenna calibration file with the UAV antenna added | no |

### 📥 Instructions to Get the Data

Due to GitHub's file size limits, the raw data and products are hosted on **Zenodo**.

1. **Download the dataset:** [https://doi.org/10.5281/zenodo.25633709](https://doi.org/10.5281/zenodo.25633709)
2. **Extract** the archive and place the files directly into this (`6.Example/`) folder.
3. **Verify** that the files marked with "no" in the table are present.

The products are the rapid MGEX products of Wuhan University for day 309 of 2022 (`ftp://igs.gnsswhu.cn/pub/whu/phasebias/2022/`). The orbits, clocks and biases must belong to the same analysis center, and the ANTEX file to their reference frame.

### 📡 Receiver Antenna

The antenna of the UAV (Tallysman HC882E, embedded) is not in the IGS antenna file and has no calibration. One block, `TALHC882E NONE`, was added to `igs14.atx` with the nominal phase center offsets of the datasheet (34 mm for L1, 38 mm for L2/E5b, no PCV). The RINEX header names this antenna.

For your own aircraft, write the antenna type into the RINEX header or into `options.AntType`. If the IGS file does not include it, give the antenna in a separate file (`files.uatx`).

### ▶️ Run

Run `proc_example.m` in MATLAB. It sets the paths, lists missing input files and does the following steps:

1. PPP-AR trajectory of the antenna (IGS14), written to `FLY_0098.pos`
2. Camera positions at the image times with the lever arm (IGS14), written to `output.txt`
3. Transformation to TUREF (ITRF96, epoch 2005.0), the frame of the ground control points
4. Pix4D camera input, written to `FLY_0098_pix4d_input.csv`
5. Comparison with the RTKLIB PPK camera positions

The graphical user interface does steps 1 and 2 with the same files. The script overwrites the supplied `output.txt`.

The lever arm from the antenna to the camera is `[0.3054 0.022 0.0478]` m (forward, right, down). Enter the values of your own aircraft, or `[0 0 0]` for the antenna positions. For a flight outside Türkiye, set `toTUREF = false` and use the transformation of your own country.

### ✅ Expected Result

About 68 % of the epochs have fixed ambiguities. The differences from the RTKLIB PPK camera positions (PPPH-UAV minus RTKLIB) at the 1770 images are:

| | North (cm) | East (cm) | Up (cm) |
| --- | --- | --- | --- |
| Mean | -1.1 | -0.4 | -1.7 |
| RMS | 1.7 | 0.9 | 2.8 |

Both solutions use the same observations, camera events, attitude angles and lever arm. They differ only in the GNSS trajectory.

---
**Reference:**
For more details, please refer to the main repository [README](../README.md) or the published paper: [10.1007/s10291-026-02051-7](https://doi.org/10.1007/s10291-026-02051-7)
