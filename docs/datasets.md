# Datasets and citations

Every example on this site, apart from the two simulation tutorials,
analyses published data. If you reanalyse one of these datasets, or reuse
a figure built from it, cite the original study and the data deposit
listed below, as well as [unwrap](index.md#citation). The data deposit is
the published archive of the raw recordings. The copy that the examples
download lives in [`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data),
reformatted (split, converted to Parquet or cropped) as described in that
repository's README.

The [regression tutorial](notebooks/circular_regression.ipynb) and the
[normative and mechanistic interpretations](notebooks/normative_mechanistic.ipynb) example simulate
their own data, so there is nothing to cite for them beyond unwrap.

<!-- dataset-citations -->

<a id="unwrap-data"></a>

## The unwrap-data repository

[`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data) holds the
copies of the datasets above that the examples download. Its data are
licensed under CC BY 4.0 unless a dataset above says otherwise. Cite it
when you use the reformatted files, the zebra flights that are first
released there, or the saved fits. The saved model fits (`fit_cache/`)
now live in [`jgraving/unwrap-fits`](https://github.com/jgraving/unwrap-fits),
under the same paths; snapshots made before the split also stay in
unwrap-data's history at the commits the figure scripts pin.

=== "Plain text"

    ```text
    Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J. unwrap-data: datasets and model fits for Unwrapping Circular Statistics with Bayesian Multilevel Models. https://github.com/jgraving/unwrap-data
    ```

=== "BibTeX"

    ```bibtex
    @misc{unwrap_data,
      author = {Graving, J. M. and Sayin, S. and Costelloe, B. R. and Goldshtein, A. and Foster, J. J.},
      title  = {unwrap-data: datasets and model fits for {Unwrapping Circular Statistics with Bayesian Multilevel Models}},
      url    = {https://github.com/jgraving/unwrap-data}
    }
    ```
