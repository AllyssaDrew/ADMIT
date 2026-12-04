Choosing the inclusion window for an admixture-mapping cohort
================

## Overview

This vignette walks through choosing the inclusion window for an
admixture-mapping scan with ADMIT. The workflow has three steps:

1.  measure the background false-call rate ε₀ of your local-ancestry
    caller in your own cohort;
2.  choose a reliability curve: a shipped curve, a shipped curve
    rescaled to your caller, or one you calibrate;
3.  compute the detection- and estimation-optimal windows.

The examples use 52,639 UK Biobank participants with RFMix v2 calls and
African as the focal ancestry. Steps that need individual-level data are
shown with their output rather than run.

## Why reliability sets a window

Admixture mapping regresses a trait on local ancestry, so each
individual contributes information in proportion to the variance of
their local ancestry across the genome, 2q(1 − q). This variance
vanishes as global ancestry q approaches 0 or 1. The caller’s error does
not: an individual who carries no focal ancestry still receives focal
calls at a background rate ε₀. Reliability, the share of an individual’s
called variance that is signal, therefore falls steeply at low q:

``` r
q <- 10^seq(-4, -0.5, length.out = 200)
plot(q, adm_reliability(q, eps0 = 1.4e-3), type = "l", log = "x", lwd = 2,
     xlab = "global focal ancestry q", ylab = "reliability")
```

![](admit_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

An individual raises the power of the scan only when their reliability
exceeds about half the pooled reliability of those already included.
This half-reliability rule turns into a window on global ancestry whose
lower bound sits at a few multiples of ε₀.

## Step 1: measure ε₀

`adm_eps0()` takes the global ancestry proportions and the genome-wide
mean focal local-ancestry dosage of each individual. It estimates ε₀
from individuals who are near-pure in a non-focal ancestry:

``` r
eps <- adm_eps0(global_Q, local_dosage = my_dosage, focal = "AFR", pure_cut = 0.99)
eps
#> Background false-call rate for focal AFR
#>   eps0 = 0.000587   (sd across the reference group 0.000825)
#>   reference: 39,069 of 52,639 individuals, >99% in a single non-focal ancestry
```

The reference group is defined on the other ancestries. Selecting
individuals whose focal estimate is near zero would keep the ones the
caller got right and underestimate ε₀. For South Asian ancestry in UK
Biobank, the focal-estimate rule keeps 1,956 individuals, whereas the
non-focal rule keeps 39,737 and measures the higher rate the caller
actually has (0.0044).

## Step 2: choose a reliability curve

ADMIT ships seven reliability curves. Each was measured on simulated
genomes of known ancestry, built genome-wide from individuals that the
caller’s reference panel does not contain. For RFMix 2 with a
446-individual, five-ancestry HGDP + 1000 Genomes reference there are
two, African and South Asian ancestry on a European background (5,489
and 5,563 genomes). For FLARE 0.6.0 with the reference panel released by
All of Us (2,876 individuals) there are five: African ancestry on a
European background (6,500 genomes), South Asian ancestry on a European
and on an African background (6,486 and 3,000) and Indigenous American
ancestry on a European and on an African background (2,981 and 835). A
curve belongs to a caller, a reference panel and a pair of ancestries:

``` r
head(adm_curve("AFR"), 4)            # RFMix by default; adm_curve("AFR", caller = "FLARE") for FLARE
#>   focal caller background        q_hat            a            w            v
#> 1   AFR  RFMix   European 0.0000000000 0.0000000000 0.0000000000 9.245407e-06
#> 2   AFR  RFMix   European 0.0002622378 0.0000348078 0.0005186434 5.749640e-05
#> 3   AFR  RFMix   European 0.0006993007 0.0002449357 0.0014453090 2.706025e-04
#> 4   AFR  RFMix   European 0.0010489510 0.0006965055 0.0021839857 7.851074e-04
#>      n        rho
#> 1 1155 0.00000000
#> 2  444 0.06711316
#> 3  393 0.16946940
#> 4  108 0.31891487
```

A measured curve is the default because the one-parameter closed form in
`adm_reliability()` gets the scaling with ε₀ right but not the level. On
the UK Biobank cohort:

|                          | closed form    | measured curve |
|--------------------------|----------------|----------------|
| reliability at q̂ ≈ 0.001 | 0.77           | **0.30**       |
| detection-optimal cut    | 0.00084        | **0.0020**     |
| efficiency at that cut   | 0.97 (claimed) | **0.89**       |

The closed form places the cut more than twofold too low and reports an
efficiency the scan does not reach; at its cut the measured efficiency
is 0.88. `adm_threshold()` warns when it is used without a curve.

### Transferring a curve to another caller

The background rate sets where reliability falls, so a curve measured
for one caller can be moved toward another by rescaling global ancestry
with the ratio of their background rates. This is an approximation, and
the two shipped curves for African ancestry show how far it reaches.
They were measured with different reference panels, and their ε₀ differ
3.0-fold (5.1 × 10⁻⁴ for RFMix and 1.56 × 10⁻³ for FLARE):

| q/ε₀               | 1.5   | 7.5   | 38    | 150   |
|--------------------|-------|-------|-------|-------|
| reliability, RFMix | 0.204 | 0.780 | 0.959 | 0.971 |
| reliability, FLARE | 0.029 | 0.658 | 0.940 | 0.983 |

On the rescaled axis the two curves agree where global ancestry is high
and differ where it is low. The window is less sensitive than the curve.
On the UK Biobank distribution of global ancestry, and judged by FLARE’s
own curve, a FLARE user who chooses the window from the rescaled RFMix
curve retains an efficiency of 0.925, against 0.929 from FLARE’s own
curve and 0.854 from the RFMix curve without rescaling:

``` r
cur <- adm_rescale(adm_curve("AFR"), eps0_to = eps)
```

`adm_rescale()` warns when the two rates are far apart. Rescale between
callers of similar ε₀ and similar reference panels; otherwise calibrate
a curve.

### Calibrating a curve for a new caller

For a caller or reference panel unlike the shipped ones, calibrate a
curve directly. ADMIT holds out founders, simulates admixed genomes with
your cohort’s ancestry distribution, and scores your caller’s output
against the known truth. You run the caller yourself:

``` r
split <- adm_holdout(ref_pop, frac = 0.25)            # founders the caller will not see

sim <- adm_simulate(hap, hap_pop, site, map,
                    q_dist = global_Q$AFR,            # your cohort's ancestry distribution
                    focal = "AFR", out_dir = "sim/")  # writes sim/sim_query.vcf

# run your caller on sim/sim_query.vcf against the reduced reference panel, then:
cur <- adm_score(sim, called = "sim/calls.msp.tsv", format = "msp")
```

`adm_score()` reads RFMix and Gnomix `.msp.tsv` output, FLARE ancestry
VCFs, or a pre-parsed matrix. Simulate genome-wide: the window is set
where focal tracts are rarest, and an individual with q = 0.005 carries
on average 1.4 focal tracts across the genome but 0.03 on chromosome 22.

## Step 3: compute the window

``` r
th <- adm_threshold(q_hat = global_Q$AFR, curve = "AFR", eps0 = eps)
th
#> Inclusion window  [measured curve]
#>
#>   detection optimum    0.00198    efficiency 0.893   keeps 7,438
#>   estimation optimum   0.00241    efficiency 0.891   keeps 6,160
#>
#>   recommended window   0.00198 to 0.00241   (anything inside is within reach of both)
#>
#>   plateau              0.000688 to 0.00382   (efficiency within 0.02 of the optimum)
#>   conservative end     0.00382    efficiency 0.876   keeps 3,705
#>   Power cannot separate cuts inside the plateau. The conservative end costs at most
#>   0.02 of efficiency and drops 3,733 individuals whose calls are least reliable.
plot(th)
```

The detection optimum maximizes the non-centrality of the test. The
estimation optimum minimizes the mean squared error of the effect
estimate, because a looser window shrinks the standard error but
attenuates the estimate. Any cut between the two serves both purposes.
Efficiency is flat near its maximum: halving or doubling the
detection-optimal cut costs less than 0.02, and the plateau line reports
the whole range of cuts that power cannot tell apart.

To evaluate cuts you are considering, including a convention you want to
compare against, use `adm_efficiency()`. It returns the number of
individuals retained, the efficiency, and the attenuation factor R:

``` r
adm_efficiency(global_Q$AFR, curve = "AFR", cuts = c(0.002, 0.005, 0.02, 0.05))
#>     cut    n   eff     R
#> 1 0.002 7369 0.893 0.946
#> 2 0.005 2629 0.859 0.968
#> 3 0.020 1312 0.806 0.971
#> 4 0.050  981 0.755 0.971
```

On UK Biobank, ADMIT returns 0.0020–0.0024 for African and 0.0084–0.025
for South Asian ancestry. The South Asian window is higher because RFMix
assigns South Asian ancestry to unadmixed individuals at a higher rate,
and its efficiency is lower (0.49 against 0.89) because South Asian
ancestry is called less reliably at every level of global ancestry.

Above a global ancestry of 30%, the curves assume more variance of local
ancestry along the genome than real calls show, mostly because a person
with one parent of each ancestry carries one copy at every position. If
you pass `call_var`, the variance of each individual’s called dosage
along the genome, `adm_threshold()` and `adm_efficiency()` use the
observed value there. On UK Biobank this lowers the predicted efficiency
slightly and leaves the detection optimum where it was.

## Using the window in a scan

The window optimizes the contrast between the focal ancestry and the
reference ancestry. In cohorts with more than two ancestries, model the
local dosages of the other non-reference ancestries in the association
test itself; narrowing the window does not remove their contribution and
costs information.
