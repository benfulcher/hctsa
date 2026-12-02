<p align="center"><img src="img/hctsa_logo_banner.png" alt="hctsa logo" height="180"/></p>

<h1 align="center"><em>hctsa</em></h1>

<p align="center">
 	<a href="https://github.com/benfulcher/hctsa/actions/workflows/run-unit-tests.yaml"><img src="https://github.com/benfulcher/hctsa/actions/workflows/run-unit-tests.yaml/badge.svg" height="20"/></a>
 	<a href="https://zenodo.org/badge/latestdoi/10790340"><img src="https://zenodo.org/badge/10790340.svg" height="20"/></a>
    <a href="https://creativecommons.org/licenses/by-nc-sa/4.0/"><img src="https://img.shields.io/badge/License-CC_BY--NC--SA_4.0-lightgrey.svg" height="20"/></a>
    <a href="https://www.gnu.org/licenses/gpl-3.0"><img src="https://img.shields.io/badge/License-GPLv3-blue.svg" height="20"/></a>
</p>

_hctsa_ is a Matlab software package for running highly comparative time-series analysis.
It extracts thousands of time-series features from a collection of univariate time series and includes a range of tools for visualizing and analyzing the resulting time-series feature matrix, including:

1. Normalizing and clustering time-series data;
2. Producing low-dimensional representations of time-series data;
3. Identifying and interpreting discriminating features between different classes of time series; and
4. Fitting and evaluating multivariate classification models.

__Feel free to [email me](mailto:ben.d.fulcher@gmail.com) for advice on applications__ of _hctsa_ :nerd_face:

> :snake: **Python:** _hctsa_ now receives bug fixes only, and the feature library is developed in [_pyhctsa_](https://github.com/DynamicsAndNeuralSystems/pyhctsa).
> _pyhctsa_ 2.0 is an independent implementation in native Python (`pip install pyhctsa`, no Matlab needed) that computes 6406 features: 6166 from the operations of _hctsa_ and 240 new ones.

## Installation and quick start :arrow_down:

For users _familiar with git_ (recommended), please [make a fork](https://help.github.com/articles/fork-a-repo/) of the repo and then clone it to your local machine.
To update, after setting an upstream remote (`git remote add upstream git://github.com/benfulcher/hctsa.git`) you can use `git pull upstream main`.
To obtain the latest toolboxes (like the optimized _catch22_ feature set) in one step, clone with `git clone --recurse-submodules`; otherwise `startup.m` will fetch the _catch22_ submodule for you automatically the first time it runs.

Users _unfamiliar with git_ can instead download the repository by clicking the green "Code" button then "Download ZIP".

Once downloaded, you can install _hctsa_ by running the `install.m` script (see [docs](https://time-series-features.gitbook.io/hctsa-manual/) for details), and then compute and explore a time-series feature matrix for a sample time-series dataset in a few lines of code:

```matlab
TS_Init('INP_test_ts.mat','hctsa'); % format time series into HCTSA.mat
TS_Compute;                         % compute all features (uses Parallel Computing Toolbox if available)
TS_Normalize;                       % normalize the resulting feature matrix, into HCTSA_N.mat
TS_Cluster;                         % cluster time series and features by similarity
TS_PlotDataMatrix;                  % plot the clustered feature matrix
```

See the [docs](https://time-series-features.gitbook.io/hctsa-manual/) for how to bring in your own time-series data and for the many other analysis and visualization tools available.

<p align="center"><img src="img/eeg_lowdim_demo.gif" alt="hctsa low-dimensional feature-based projection of EEG time series, clicking through points to inspect the underlying time series" width="420"/></p>

## Documentation &#x1F4D6;

__Comprehensive documentation__ for _hctsa_, from getting started through to more advanced analyses is on [GitBook](https://time-series-features.gitbook.io/hctsa-manual/).

There is also a lot of additional information in these docs, including:

- :point_right: Information about alternative feature sets (including the much faster [catch22](https://github.com/DynamicsAndNeuralSystems/catch22)), and information about other time-series packages available in R, python, and Julia.
- :wavy_dash: The accompanying time-series data archive for this project, [_CompEngine_](http://www.comp-engine.org).
- :floppy_disk: Downloadable _hctsa_ feature matrices from time-series datasets with example workflows.
- :computer: Resources for [distributing an _hctsa_ computation](https://github.com/benfulcher/distributed_hctsa) on a computing cluster.
- :closed_book: A list of publications that have used _hctsa_ to address different research questions.
- :information_desk_person: Frequently asked questions about _hctsa_ and related feature-based time-series analyses.

## Acknowledgement :+1:

If you use this software, please read and cite these open-access articles:

- &#x1F4D7; B.D. Fulcher and N.S. Jones. [_hctsa_: A computational framework for automated time-series phenotyping using massive feature extraction](http://www.cell.com/cell-systems/fulltext/S2405-4712%2817%2930438-6). _Cell Systems_: __5__, 527 (2017).
- &#x1F4D7; B.D. Fulcher, M.A. Little, N.S. Jones. [Highly comparative time-series analysis: the empirical structure of time series and their methods](https://doi.org/10.1098/rsif.2013.0048). _J. Roy. Soc. Interface_: __10__, 83 (2013).

Feedback, as [email](mailto:ben.d.fulcher@gmail.com), [GitHub issues](https://github.com/benfulcher/hctsa/issues) or [pull requests](https://help.github.com/articles/using-pull-requests/), is much appreciated.

__For commercial use of _hctsa_, including licensing and consulting, contact [Engine Analytics](http://www.engineanalytics.org/).__

## Licenses

Two licenses apply to the two core functionalities of _hctsa_:

1. The framework for running _hctsa_ analyses and visualizations is licensed as the [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License](http://creativecommons.org/licenses/by-nc-sa/4.0/).
A license for commercial use is available from [Engine Analytics](http://www.engineanalytics.org/).

2. Code for computing features from time-series data is licensed as [GNU General Public License version 3](http://www.gnu.org/licenses/gpl-3.0.en.html).

Many features in _hctsa_ rely on external packages (provided for convenience in the `Toolboxes` directory, which each have their own associated license, outlined below) and [Matlab Add-On Toolboxes](https://au.mathworks.com/products.html).
Note that, in the case that some of them are unavailable, _hctsa_ can still be used, but only a reduced set of time-series features will be computed.

**Matlab version**: R2022a or later.

**Matlab Add-On Toolboxes**: Statistics and Machine Learning, Signal Processing, Curve Fitting, Wavelet, and Econometrics.

**External Packages (provided):**
- [_TISEAN_ package for nonlinear time-series analysis](https://www.pks.mpg.de/tisean/), version 3.0.1 with the authors' unreleased fixes and hctsa's fixes, maintained at [DynamicsAndNeuralSystems/tisean](https://github.com/DynamicsAndNeuralSystems/tisean) and included here as a git subtree (GPL license).
- Joseph T. Lizier's [Java Information Dynamics Toolkit (JIDT)](https://github.com/jlizier/jidt) for studying information-theoretic measures of computation in complex systems, version 1.3 (GPL license).
- Time-series analysis code developed by [Michael Small](http://staffhome.ecm.uwa.edu.au/~00027830/code.html) (unlicensed).
- Max Little's [Time-series analysis code](http://www.maxlittle.net/software/index.php) (GPL license).
- Sample Entropy code from [Physionet](https://archive.physionet.org/faq.shtml#license) (GPL license).
- [_ARFIT_ Toolbox for AR model estimation](http://climate-dynamics.org/software/#arfit) (unlicensed).
- [_gpml_ Toolbox for Gaussian Process regression model estimation, version 3.5](http://www.gaussianprocess.org/gpml/code/matlab/doc/) (FreeBSD license).
- Danilo P. Mandic's [delay vector variance code](http://www.commsp.ee.ic.ac.uk/~mandic/dvv.htm) (GPL license).
- Zoubin Ghahramani's [Hidden Markov Model (HMM) code](http://mlg.eng.cam.ac.uk/zoubin/software.html) (MIT license).
- Danny Kaplan's Code for embedding statistics (GPL license).
- Ulrich Bauer's [_ripser_ persistent homology tool, version 1.2.1](https://github.com/Ripser/ripser) (MIT license).
- Tolga Esat Özkurt's [nonlinearity measure code](https://github.com/tolgaozkurt/nonlinearity_measure) ([Özkurt et al., 2020](https://doi.org/10.1016/j.neuroimage.2020.117356)) (unlicensed).
- The [_catch22_ feature set](https://github.com/DynamicsAndNeuralSystems/catch22), included as a git submodule (GPL license).
