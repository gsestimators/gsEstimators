# Expected outputs recorded from the package on 11 Dec 2026, after the exact
# density functions (no eps), the estimator fixes, the planned information
# input and the deterministic pmvnorm (Miwa) in psnorm()/dsnorm(). Seed 2026
# before each call, see run_case(). Text results are compared with whitespace
# collapsed.
expected <- list(
  binary_single_2 = list(
    ovr_mle = 0.126748251748252,
    stg1_mle = 0.073019801980198,
    mue = 0.0919722335722843,
    umvue = 0.0852753436127548,
    ubc_mle = 0.124372959515161,
    cmle = 0.255952380952381,
    cmue = 0.227240572121952,
    umvcue = 0.226480718397521,
    cbc_mle = 0.227626021703399
  ),
  binary_two_2 = list(
    ovr_mle = 0.136989875795846,
    stg1_mle = 0.143615392467082,
    mue = 0.134164793876039,
    umvue = 0.127847109186219,
    ubc_mle = 0.132798545944198,
    cmle = 0.113899613899614,
    cmue = 0.185089748098214,
    umvcue = 0.172351857893115,
    cbc_mle = 0.190861178397962
  ),
  normal_single_2 = list(
    ovr_mle = 3,
    stg1_mle = 2.2,
    mue = 2.37049993026327,
    umvue = 2.05158585319685,
    ubc_mle = 2.82998003749646,
    cmle = 3.61818181818182,
    cmue = 3.74305673170153,
    umvcue = 3.73286549957311,
    cbc_mle = 3.74832832575293
  ),
  normal_parallel_2 = list(
    ovr_mle = 3.2,
    stg1_mle = 2.2,
    mue = 2.96112752924965,
    umvue = 2.59085889002223,
    ubc_mle = 2.94500338808257,
    cmle = 3.97272727272727,
    cmue = 3.70065892895788,
    umvcue = 3.67069994861919,
    cbc_mle = 3.71548089487203
  ),
  normal_crossover_2 = list(
    ovr_mle = 1.6,
    stg1_mle = 1.1,
    mue = 1.4805679222482,
    umvue = 1.29542944501111,
    ubc_mle = 1.47250186009586,
    cmle = 1.98636363636364,
    cmue = 1.85033139209425,
    umvcue = 1.8353499743096,
    cbc_mle = 1.85774056945323
  ),
  binary_single_3 = list(
    ovr_mle = 0.138157894736842,
    stg1_mle = 0.073019801980198,
    mue = 0.0678415444321158,
    umvue = 0.0651729524874375,
    ubc_mle = 0.13483720724814,
    cmle = 0.172872340425532,
    cmue = 0.358491827441869,
    umvcue = 0.359683136823126,
    cbc_mle = 0.35986410449994
  ),
  binary_two_3 = list(
    ovr_mle = 0.13859649122807,
    stg1_mle = 0.143615392467082,
    mue = 0.120183554129579,
    umvue = 0.108933857329919,
    ubc_mle = 0.131644150151587,
    cmle = 0.14477335800185,
    cmue = 0.243230535058607,
    umvcue = 0.238879828278628,
    cbc_mle = 0.245540777118279
  ),
  normal_single_3 = list(
    ovr_mle = 2.5,
    stg1_mle = 2.2,
    mue = 1.38798928126564,
    umvue = 1.30522041570562,
    ubc_mle = 2.33764924650758,
    cmle = 1.28125,
    cmue = 5.39265720852233,
    umvcue = 5.38899324657151,
    cbc_mle = 5.39547193230777
  ),
  normal_parallel_3 = list(
    ovr_mle = 2.6,
    stg1_mle = 2.2,
    mue = 1.95509054462876,
    umvue = 1.76202458392925,
    ubc_mle = 2.42869835940712,
    cmle = 1.1375,
    cmue = 4.64159475695455,
    umvcue = 4.61539261757338,
    cbc_mle = 4.655690935114
  ),
  normal_crossover_3 = list(
    ovr_mle = 1.3,
    stg1_mle = 1.1,
    mue = 0.97754532755612,
    umvue = 0.881012291964623,
    ubc_mle = 1.21434908346218,
    cmle = 0.56875,
    cmue = 2.32081256360326,
    umvcue = 2.30769630878669,
    cbc_mle = 2.32784546755751
  ),
  normal_parallel_stop1 = list(
    ovr_mle = 3.5,
    stg1_mle = 3.5,
    mue = 3.39188922809314,
    umvue = 3.5,
    ubc_mle = 3.2295245200554,
    cmle = "Conditioning on a stage greater than maximum trial stage",
    cmue = -5.82660409040935,
    umvcue = 3.5,
    cbc_mle = -9.99253583160661
  ),
  binary_two_bad = list(
    ovr_mle = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage"),
    stg1_mle = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage"),
    mue = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage",
      "Upper search limit must be greater than lower"),
    umvue = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage"),
    ubc_mle = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage",
      "Upper search limit must be greater than lower"),
    cmle = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage"),
    cmue = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage",
      "Upper search limit must be greater than lower"),
    umvcue = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage"),
    cbc_mle = c(
      "Length of list of cumulative control arm sample sizes must equal the realised trial stage",
      "Number of events in the control arm must be less than the sample size at each stage",
      "Upper search limit must be greater than lower")
  ),
  normal_single_bad = list(
    ovr_mle = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages"),
    stg1_mle = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages"),
    mue = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds",
      "Search region must be of length 2"),
    umvue = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds"),
    ubc_mle = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds",
      "Search region must be of length 2"),
    cmle = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "Conditioning on first stage is just the stage 1 MLE"),
    cmue = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds",
      "Search region must be of length 2"),
    umvcue = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds"),
    cbc_mle = c(
      "Variance must be strictly positive",
      "Length of list of cumulative experimental arm sample sizes must equal the realised trial stage",
      "List of cumulative experimental arm sample sizes must be strictly increasing",
      "Length of list of experimental arm means must equal the realised trial stage",
      "Stage reached cannot be greater than maximum stages",
      "List of Superiority bounds must be same length as the list Futility bounds",
      "Search region must be of length 2")
  )
)
