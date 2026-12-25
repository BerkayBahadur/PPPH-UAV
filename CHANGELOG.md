# Changelog

All notable changes to PPPH-UAV are documented in this file. Version numbers follow [Semantic Versioning](https://semver.org/).

## [2.0.0] - 2026-12-25

New version of the software by Berkay Bahadur. Items marked with **[results]** change the computed positions, so v2.0.0 does not give the same results as v1.0.0 for the same data.

### Added
- **[results]** Automatic selection of the frequency pair and tracking mode for every satellite (`signal_config.m`, `s_obs.m`, `get_osb.m`). New pairs: GPS L1/L5, Galileo E1/E5b, BeiDou B1I/B2I and B1C/B2a.
- **[results]** A-priori position of every epoch from the code observations (`c_spp.m`, `c_apos.m`). v1.0.0 used the approximate position of the RINEX header.
- **[results]** Forward-backward smoothing of the positions and a two-rate filter for high-rate kinematic data.
- **[results]** Cycle-slip detection with persistence check and Doppler, and repair of slips of known size (`d_cycslp2.m`).
- **[results]** Correction of unflagged half-cycle offsets (`d_halfcyc.m`) and of the BeiDou-2 satellite-induced code bias (`c_bdsmp.m`).
- **[results]** Holding of validated integer ambiguities and their feedback to the filter, ratio test, and test of the fixed position against the float position.
- Optional models, switched off by default: ocean tide loading, tropospheric gradients, receiver antenna PCV and GLONASS inter-frequency code bias.
- Solution file of every epoch with standard deviations and fixed/float flag (`write_solution.m`).
- Horizontal and vertical accuracy of every camera position in `output.txt`.
- One list of all options with their defaults and a check of the option names and values (`default_options.m`, `check_options.m`).
- User antenna file, warning for inconsistent product and antenna frames, and loss-of-lock indicators and GLONASS frequency channels from the RINEX file.
- Example script from the raw observations to the camera input file of the photogrammetric software, with transformation to TUREF and comparison with an RTKLIB PPK solution.
- `LICENSE` (GNU General Public License v3) and `.gitignore`.

### Changed
- **[results]** The kinematic position is modeled as white noise. v1.0.0 used a random walk of 0.1 m²/s.
- **[results]** Default process noise of the troposphere: 1e-8 m²/s (1e-7 m²/s in v1.0.0).
- **[results]** Default a-priori standard deviation of the position: 10 m (0 m in v1.0.0).
- **[results]** Elevation weighting: a² + b²/sin²(e) with a²/b² = 2.85 (1/sin²(e) in v1.0.0).
- **[results]** Robust filter: IGG III with the w-test, thresholds 2.5 and 4.5, code and phase scaled separately.
- **[results]** Ambiguity resolution: wide-lane threshold 0.30 cycles with additional precision tests, at least 6 narrow-lane ambiguities, and partial fixing that drops the ambiguity agreeing worst with its integer.
- **[results]** Arcs are screened with a 120 s moving median of the Melbourne-Wübbena combination instead of the arc mean.
- **[results]** Azimuth-dependent antenna corrections are interpolated in azimuth and elevation.
- **[results]** BeiDou signals tracked on the Q or X channel no longer use the bias of the I channel.
- The graphical user interface is written in code (`PPPH_UAV.m`) and replaces the App Designer file `PPPH_UAV.mlapp`. Configurations saved with v1.0.0 cannot be loaded.
- `output.txt` has 9 columns. The two accuracy columns were added after the 7 columns of v1.0.0. By default the interface writes the file into the folder of the image metafile.
- Outputs of `modelandfiltering`: `pks` holds the variances of the states (epochs x states) instead of the full covariance matrices, `fxpos` has the receiver clock offset as fourth column, and `ress` has four layers.
- The LAMBDA 3.0 and Ps-LAMBDA packages were replaced by `f_ils.m` and `f_lambda.m`, and the GPT3 and VMF3 routines by `t_gpt3.m` and `t_vmf3.m`. The Statistics and Machine Learning Toolbox is no longer needed.
- The example uses the rapid MGEX products of Wuhan University (WUM) with `igs14.atx`.

### Fixed
- **[results]** The receiver clock offset is taken into account when the trajectory is interpolated to the camera events. In v1.0.0 it caused an error along the flight direction.
- **[results]** The covariance matrix of the narrow-lane ambiguities is given to the integer search in cycles². It was in m².
- **[results]** Satellites with a wide-lane ambiguity of 0 are no longer excluded from ambiguity resolution.
- **[results]** Variance factor of the ionosphere-free combination: a₁² + a₂² instead of a₁ + a₂.
- **[results]** GLONASS satellites never take part in ambiguity resolution. v1.0.0 included them when the bias file had GLONASS code biases.
- **[results]** Process noise is scaled with the actual time between the epochs, also after data gaps.
- **[results]** Satellite antenna corrections are read from the ANTEX record that is valid on the observation day.
- A missing observation no longer changes the order of the code and phase rows in the filter.
- Camera events outside the trajectory are skipped with a warning instead of being extrapolated.
- Call of the missing function `leapsec` for time systems other than GPS.

## [1.0.0] - 2026-12-25

First official release. This is the version published in *GPS Solutions* (published online on 11 March 2026):

> Bahadur, B., Altuntas, C., Demirel, Y., Ocalan, T., Türk, T. (2026). PPPH-UAV: an open-source software to process raw GNSS data obtained from unmanned aerial vehicles for generating photogrammetric products. *GPS Solutions*, 30, 89. https://doi.org/10.1007/s10291-026-02051-7

### Added
- `CITATION.cff` and `CHANGELOG.md`.
- Version, requirements, input/output and citation information in `README.md`.

The source code and the graphical user interface are unchanged since the publication of the paper.

[2.0.0]: https://github.com/BerkayBahadur/PPPH-UAV/releases/tag/v2.0.0
[1.0.0]: https://github.com/BerkayBahadur/PPPH-UAV/releases/tag/v1.0.0
