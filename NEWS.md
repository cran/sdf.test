# sdf.test 0.1.0

* Added a `NEWS.md` file to track changes to the package.
* Faster computation of the empirical null distribution.
* Parallel computation now checks that 'foreach' and 'doParallel' are installed.
* Fixed an example that requested more cores than CRAN allows.
* The EEG application from the paper is now a demo: demo("eeg", package = "sdf.test").