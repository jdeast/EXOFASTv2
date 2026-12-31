pro fithat3, debug=debug, verbose=verbose, maxsteps=maxsteps, nthin=nthin, $
             nthread=nthread, outpath=outpath

path = filepath('',root_dir=getenv('EXOFAST_PATH'),subdir=['examples','hat3'])

if n_elements(outpath) eq 0 then $
   outpath = filepath('',root_dir=getenv('HOME'),subdir=['modeling','hat3','fitresults'])

;; Fit using the Torres relation, ~replicating the exofastv1 paper.
;; Note three intentional differences:
;;
;;   1) The v1 paper's values of the transit probabilities are wrong
;;      by a factor of rstar (in units of rsun), fixed here.
;;
;;   2) The v1 paper's prior on mp is uniform in logK (~log mp when mp
;;      << mstar). Ours is linear in mp, leading to 0.2 sigma
;;      differences and 30% difference in uncertainties.
;;
;;   3) The v1 paper's handling of errors is different. It prefits the
;;      data, then scales the errors by
;;      sqrt(chi2/chisqr_cvf(0.5,dof)). We fit a jitter variance term.

exofastv2, nplanets=1, tranpath=path+'n20070428.Sloani.KepCam.dat', $
           rvpath=path+'HAT-3b.*.rv',priorfile=path+'hat3.torres.priors', $
           prefix=outpath +'HAT-3b.Torres.', maxsteps=maxsteps, $
           nthin=nthin, circular=[1], fitrv=[1],fittran=[1], $
           debug=debug, verbose=verbose, /nomist, /torres, nthread=nthread


end
