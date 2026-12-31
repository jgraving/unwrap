Start here with your own headings
---------------------------------
 - AnalyzeYourData.m        a table of headings, with or without a treatment and
                            repeated measurements of the same individuals

Classical tests
---------------
 - ClassicalTests.m         nine common circular tests (circ_rtest, circ_vtest,
                            circ_wwtest, ...), each beside the model that answers
                            the same question, on simulated headings

Five studies
------------
 - PeriwinkleRegression.m   a heading and a continuous predictor
                            (compare circ_corrcl in CircStat)
 - BeetleLightPollution.m   two treatments, repeated measurements
                            (compare circ_wwtest and circ_ktest)
 - BatHoming.m              a mixture of directed steps and steps in any direction
 - LocustDecision.m         a mixture of two directions
 - BearActivity.m           events over the day
                            (compare circ_rtest on times of day)

Your own predictors
-------------------
 - MatlabOnly.m                  the smallest model built with makeModel
 - CircularDatasetStructures.m   models of eight simulated datasets, and their
                                 comparison

All of these need no toolbox and no Stan, and run in MATLAB and in GNU Octave.
Open one and run it. Set quickTest = true first for a short test.
tests/runTests.m tests the functions in unwrap_functions/.
CircularDatasetStructures.pdf shows results of an earlier version, which used
hmcSampler of the Statistics and Machine Learning Toolbox.

The guide is at https://circularstats.org/unwrap/api-matlab/

Stan example: UnwrapStan.m
-------------------------
The following setup instructions apply only to UnwrapStan.m.
Before running
make sure you have installed:
 - https://github.com/brian-lau/MatlabStan
 - https://github.com/brian-lau/MatlabProcessManager/
 - cmdstant (recommended https://mc-stan.org/cmdstanr/)

 hard code the cmdstan paths and versions in:
 - stan_home.m (e.g. d = '/Users/username/.cmdstan/cmdstan-2.37.0';)
 - StanModel.m
BY SETTING

       function ver = stan_version(self)
             ver = [2, 37, 0]%for cmdstan-2.37.0
       end

AND
           if isempty(p.Results.stan_version)
             self.stan_version = [2 37 0];
 %             self.stan_version = self.get_stan_version();
          else
             self.stan_version = p.Results.stan_version;
          end

TO CORRESPOND WITH YOUR cmdstan VERSION
