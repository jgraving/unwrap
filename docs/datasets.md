# Datasets and citations

Every example on this site, apart from the simulated ones,
analyses published data. If you reanalyse one of these datasets, or reuse
a figure built from it, cite the original study and the data deposit
listed below, as well as [unwrap](index.md#citation). The data deposit is
the published archive of the raw recordings. The copy that the examples
download lives in [`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data),
reformatted (split, converted to Parquet or cropped) as described in that
repository's README.

<!-- dataset-citations-short -->

The [regression tutorial](notebooks/circular_regression.ipynb), the
[classical circular tests](notebooks/classical_tests.ipynb) and the
[normative and mechanistic interpretations](notebooks/normative_mechanistic.ipynb) use simulated
data, so there is nothing to cite for them beyond unwrap.

<!-- dataset-citations -->

<a id="unwrap-data"></a>

## The unwrap-data repository

[`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data) holds the
copies of the datasets above that the examples download. Its data are
licensed under CC BY 4.0 unless a dataset above says otherwise. Cite it
when you use the reformatted files or the zebra flights that are first
released there.

=== "Plain text"

    ```text
    Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J. unwrap-data: datasets for Unwrapping Circular Statistics with Bayesian Multilevel Models. https://github.com/jgraving/unwrap-data
    ```

=== "BibTeX"

    ```bibtex
    @misc{unwrap_data,
      author = {Graving, J. M. and Sayin, S. and Costelloe, B. R. and Goldshtein, A. and Foster, J. J.},
      title  = {unwrap-data: datasets for {Unwrapping Circular Statistics with Bayesian Multilevel Models}},
      url    = {https://github.com/jgraving/unwrap-data}
    }
    ```

<a id="unwrap-fits"></a>

## The unwrap-fits repository

[`jgraving/unwrap-fits`](https://github.com/jgraving/unwrap-fits) holds the
saved model fits that the notebooks and paper figures load
instead of refitting, licensed under CC BY 4.0. They moved there from
unwrap-data, which keeps them in its history at the commits the figure
scripts pin. Cite it when you use the saved fits.

=== "Plain text"

    ```text
    Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J. unwrap-fits: model fits for Unwrapping Circular Statistics with Bayesian Multilevel Models. https://github.com/jgraving/unwrap-fits
    ```

=== "BibTeX"

    ```bibtex
    @misc{unwrap_fits,
      author = {Graving, J. M. and Sayin, S. and Costelloe, B. R. and Goldshtein, A. and Foster, J. J.},
      title  = {unwrap-fits: model fits for {Unwrapping Circular Statistics with Bayesian Multilevel Models}},
      url    = {https://github.com/jgraving/unwrap-fits}
    }
    ```
