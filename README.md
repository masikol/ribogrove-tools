# RiboGrove tools

![](img/RiboGrove_logo.png "RiboGrove logo")

This repo contains the software for:

1. RiboGrove database creation and maintenance.

2. Conversion of RiboGrove files to files of several external formats, e.g. to a QIIME2 taxonomy file.

[RiboGrove](https://mbio.bas-net.by/cager/en/ribogrove) is a genome-based database of full-length sequences of prokaryotic 16S rRNA genes. Sequences are derived from RefSeq database.

The [main website](https://mbio.bas-net.by/cager/en/ribogrove) where RiboGrove is hosted may be unavailable outside Belarus due to technical troubles and the overall disaster. Nevertheless, RiboGrove releases are available at a Github Pages mirror: [https://masikol.github.io/](https://masikol.github.io/). We are sorry for this inconvenience.

## Contents:

1. `create_RiboGrove/`: here are the pipeline which creates a RiboGrove release.

2. Scripts in directory `data_transformation_scripts/` can help you convert RiboGrove release files to several external formats (e.g. to QIIME2-compatible taxonomy file).

3. `ribogrove_html_pages`: this should be used to create HTML pages for RiboGrove releases.

4. Scripts in directory `exploration_scripts/` are used for draw some plots and calculate some additional data for the publication etc.

5. (scripts in directory `_trash/` are deprecated)

## Releases of ribogrove-tools

Here is a list of RiboGrove database releases and corresponding ribogrove-tools releases the database was created with.

- RiboGrove database releases 1.207–7.213 -- ribogrove-tools release `1.207`.

- RiboGrove database release 8.214 -- ribogrove-tools release `8.214`.

- RiboGrove database release 9.215 -- ribogrove-tools release `9.215`.

- RiboGrove database release 10.216 -- ribogrove-tools release `10.216`.

- RiboGrove database release 11.217 -- ribogrove-tools release `11.217`.

- RiboGrove database release 12.218 -- ribogrove-tools release `12.218`.

- RiboGrove database release 13.219 -- ribogrove-tools release `13.219`.

- RiboGrove database release 14.220–17.223 -- ribogrove-tools release `14.220`.

- RiboGrove database release 18.224–19.225 -- ribogrove-tools release `19.225`.

- RiboGrove database release 20.226–21.227 -- ribogrove-tools release `20.226`.

- RiboGrove database release 22.228 -- ribogrove-tools release `22.228`.

- RiboGrove database release 23.229 -- ribogrove-tools release `23.229`.

- RiboGrove database release 24.230 -- ribogrove-tools release `24.230`.

- RiboGrove database release 25.231 -- ribogrove-tools release `25.231`.

- RiboGrove database release 26.232 -- ribogrove-tools release `26.232`.

- RiboGrove database release 27.233 -- ribogrove-tools release `27.233`.

- RiboGrove database release 28.234 -- ribogrove-tools release `28.234`.

- RiboGrove database release 29.235 -- ribogrove-tools release `29.235`.

- RiboGrove database release 30.236 -- ribogrove-tools release `30.236`.

- RiboGrove database release 31.237 -- ribogrove-tools release `31.237`.

- RiboGrove database release 32.238 -- ribogrove-tools release `32.238`.

## Python version

All Python scripts in this repo are written for Python 3 (version 3.6 or later).

## Citing RiboGrove

If you find RiboGrove useful for your research please cite:

Maxim A. Sikolenko, Leonid N. Valentovich. “RiboGrove: a database of full-length prokaryotic 16S rRNA genes derived from completely assembled genomes” // Research in Microbiology, Volume 173, Issue 4, May 2022, 103936.
(DOI: [10.1016/j.resmic.2022.103936](https://doi.org/10.1016/j.resmic.2022.103936))
