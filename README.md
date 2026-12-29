# LRSDAY

<p align="center">
  <img src="https://github.com/yjx1217/LRSDAY/blob/master/LRSDAY.logo.png" alt="LRSDAY logo" width="627" height="242"/>
</p>

**LRSDAY: Long-read Sequencing Data Analysis for Yeasts**

A highly transparent, automated and powerful computational framework for high-quality genome assembly and annotation.

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Description
Long-read sequencing technologies have become increasingly popular in genome projects due to their strengths in resolving complex genomic regions. As a leading model organism with small genome size and great biotechnological importance, the budding yeast, *Saccharomyces cerevisiae*, has many isolates currently being sequenced with long reads. However, analyzing long-read sequencing data to produce high-quality genome assembly and annotation remains challenging. Here we present LRSDAY, the first one-stop solution to streamline this process. LRSDAY can produce chromosome-level end-to-end genome assembly and comprehensive annotations for various genomic features (including centromeres, protein-coding genes, tRNAs, transposable elements and telomere-associated elements) that are ready for downstream analysis. Although tailored for *S. cerevisiae*, we designed LRSDAY to be highly modular and customizable, making it adaptable for virtually any eukaryotic organisms. 

![LRSDAY_flowchart](https://github.com/yjx1217/LRSDAY/blob/master/LRSDAY_flowchart.png)

## Key Updates (v1.8.x)
For detailed usage and deployment notes, see [GUIDE.md](GUIDE.md).

* **Assembly (`v1.8.1`)**: Added `hifiasm` (`0.25.0`) support in Module 01 (`LRSDAY.01.Long-read-based_Genome_Assembly.sh`) and `install_dependencies.sh`, including haploid/diploid modes, log diagnostics, and automatic diploid `--hom-cov` retry.
* **Assembly correction (`v1.8.0`)**: Integrated CRAQ reads-guided mis-assembly correction into Module 04 (`LRSDAY.04.Reads-guided_Assembly_Correcting.sh`) alongside RagTag/Ragout rescaffolding, centromere-guided dotplots and candidate summary tables, and optional centromere-based scaffold join correction (`CEN_CORRECT=true`).
* **Annotation (`v1.8.0`)**: Added multi-query Y′ isoform annotation (Module 13), EviAnn nuclear gene annotation (`09.Nuclear_Gene_Annotation_eviann`) for faster annotation, and the integrated `aa.annotation` workflow + resumable Make wrapper combining stages 08–15.


## Citations
Jia-Xing Yue & Gianni Liti. (2018) Long-read sequencing data analysis for yeasts. *Nature Protocols*, 13:1213–1231. 

Jia-Xing Yue, Jing Li, Louise Aigrain, Johan Hallin, Karl Persson, Karen Oliver, Anders Bergström, Paul Coupland, Jonas Warringer, Marco Cosentino Lagomarsino, Gilles Fischer, Richard Durbin, Gianni Liti. (2017) Contrasting evolutionary genome dynamics between domesticated and wild yeasts. *Nature Genetics*, 49:913-924.

## Release history
* v1.8.1 Released on 2026/12/29
* v1.8.0 Released on 2026/12/28
* v1.7.2 Released on 2023/03/20
* v1.7.1 Released on 2023/01/28
* v1.7.0 Released on 2022/12/31
* v1.6.0 Released on 2019/10/03
* v1.5.0 Released on 2019/05/13
* v1.4.0 Released on 2019/03/21
* v1.3.1 Released on 2019/01/22
* v1.3.0 Released on 2018/11/13
* v1.2.0 Released on 2018/10/15
* v1.1.0 Released on 2018/07/11
* v1.0.0 Released on 2018/02/04

## License
LRSDAY itself is distributed under the MIT license. A number of LRSDAY's dependencies (e.g. CAP3, MAKER, GATK, blat, RepBase, etc) are under more restricted licenses, for which commerical use of the software needs to be discussed with the corresponding developers.


## Requirements
### Hardware, operating system and network
This protocol is designed for a desktop or computing server running an x86-64-bit Linux operating system. Multithreaded processors are preferred to speed up the process since many steps can be configured to use multiple threads in parallel. For assembling and analyzing the budding yeast genomes (genome size = ~12.5 Mb), at least 16 Gb of RAM and 100 Gb of free disk space are recomended. More disk space is needed if you want to use LRSDAY to do Nanopore basecalling. When adapted for other eukaryotic organisms with larger genome sizes, the RAM and disk space consumption will scale up, majorly during *de novo* genome assembly (performed by [Canu](https://github.com/marbl/canu) by default. Plese refer to [Canu’s manual](http://canu.readthedocs.io/en/latest/) for suggested RAM and disk space consumption for assembling large genomes. Stable Internet connection is required for the installation and configuration of LRSDAY as well as for retrieving the test data.


### Software or library requirements
* bash (https://www.gnu.org/software/bash/)
* bzip2 and libbz2-dev (http://www.bzip.org/)
* cmake v3.2 or newer (https://cmake.org/)
* gcc and g++ v4.9.1 or newer (https://gcc.gnu.org/)
* ghostscript (https://www.ghostscript.com)
* git (https://git-scm.com/)
* gnu make (https://www.gnu.org/software/make/)
* gzip (https://www.gnu.org/software/gzip/)
* java runtime environment (JRE) v1.8.0 (https://www.java.com)
* perl v5.12 or newer (https://www.perl.org/)
* python v2.7.9 or newer (https://www.python.org/)
* python-devel
* python v3.7 or newer (https://www.python.org/)
* python3-devel
* tar (https://www.gnu.org/software/tar/)
* unzip (http://infozip.sourceforge.net/UnZip.html)
* virtualenv v15.1.0 or newer (https://virtualenv.pypa.io)
* wget (https://www.gnu.org/software/wget/)
* zlib and zlib-devel (https://zlib.net/)
