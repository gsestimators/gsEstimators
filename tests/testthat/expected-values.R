# Expected outputs recorded from the package before the refactor
# (commit 8c2c7d8, seed 2026 before each call). Text results are
# compared with whitespace collapsed.
expected <- list(
  binary_single_2 = list(
    ovr_mle = 0.126748251748252,
    stg1_mle = 0.073019801980198,
    mue = 0.0919722335720903,
    umvue = 0.0852707811454435,
    ubc_mle = 0.124373414010114,
    cmle = 0.255952380952381,
    cmue = 0.227227231085046,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 0.227610271766579
  ),
  binary_two_2 = list(
    ovr_mle = 0.136989875795846,
    stg1_mle = 0.143615392467082,
    mue = 0.134164793876845,
    umvue = 0.127847331202041,
    ubc_mle = 0.132793502144576,
    cmle = 0.113899613899614,
    cmue = 0.185089679181559,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 0.190873521912975
  ),
  normal_single_2 = list(
    ovr_mle = 3,
    stg1_mle = 2.2,
    mue = 2.37049993026215,
    umvue = 2.0515810193489,
    ubc_mle = 2.82997440411574,
    cmle = 3.61818181818182,
    cmue = 3.74305673024818,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 3.74834039280096
  ),
  normal_parallel_2 = list(
    ovr_mle = 3.2,
    stg1_mle = 2.2,
    mue = 2.96112752925287,
    umvue = 2.59085305420543,
    ubc_mle = 2.94501011725883,
    cmle = 3.97272727272727,
    cmue = 3.70065892896155,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 3.71548158331051
  ),
  normal_crossover_2 = list(
    ovr_mle = 1.6,
    stg1_mle = 1.1,
    mue = 1.69590602679798,
    umvue = "Error when computing estimator please check input/control parameters non-numeric argument to binary operator",
    ubc_mle = 1.47250206801137,
    cmle = 1.98636363636364,
    cmue = 6.54618527568372,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 1.85774971825345
  ),
  binary_single_3 = list(
    ovr_mle = 0.138157894736842,
    stg1_mle = 0.073019801980198,
    mue = 0.0678415444319545,
    umvue = 0.0651717271939884,
    ubc_mle = 0.134822272999,
    cmle = 0.172872340425532,
    cmue = 0.359790840230583,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 0.359939283350945
  ),
  binary_two_3 = list(
    ovr_mle = 0.13859649122807,
    stg1_mle = 0.143615392467082,
    mue = 0.120183350528988,
    umvue = 0.108933858098618,
    ubc_mle = 0.131629631572597,
    cmle = 0.14477335800185,
    cmue = 0.243226015089329,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 0.245523560701482
  ),
  normal_single_3 = list(
    ovr_mle = 2.5,
    stg1_mle = 2.2,
    mue = 1.38798928126357,
    umvue = 1.30522026181733,
    ubc_mle = 2.33765710323179,
    cmle = 1.28125,
    cmue = 5.39316560678961,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 5.39568576781401
  ),
  normal_parallel_3 = list(
    ovr_mle = 2.6,
    stg1_mle = 2.2,
    mue = 1.95509054687325,
    umvue = 1.76202447448456,
    ubc_mle = 2.42871356856888,
    cmle = 1.1375,
    cmue = 4.64161112492312,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 4.65568995286445
  ),
  normal_crossover_3 = list(
    ovr_mle = 1.3,
    stg1_mle = 1.1,
    mue = 0.981457228180246,
    umvue = "Error when computing estimator please check input/control parameters non-numeric argument to binary operator",
    ubc_mle = 1.21434899308237,
    cmle = 0.56875,
    cmue = 9.99994686184775,
    umvcue = "Error when computing estimator please check input/control parameters subscript out of bounds",
    cbc_mle = 2.32784036717765
  ),
  normal_parallel_stop1 = list(
    ovr_mle = 3.5,
    stg1_mle = 3.5,
    mue = "Length of list of Superiority bounds should be one less than the maximum number of stages",
    umvue = "Length of list of Superiority bounds should be one less than the maximum number of stages",
    ubc_mle = "Length of list of Superiority bounds should be one less than the maximum number of stages",
    cmle = "Conditioning on a stage greater than maximum trial stage",
    cmue = "Length of list of Superiority bounds should be one less than the maximum number of stages",
    umvcue = "Length of list of Superiority bounds should be one less than the maximum number of stages",
    cbc_mle = "Length of list of Superiority bounds should be one less than the maximum number of stages"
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
