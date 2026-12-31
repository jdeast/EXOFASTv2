;+
; NAME:
;   BJD2TARGET
; PURPOSE:
;   Iteratively calls TARGET2BJD to convert a BJD in Barycentric
;   Dynamical Time (BJD_TDB) to a BJD in the target barycenter
;   time (BJD_TARGET) within TOL days.
;
; DESCRIPTION:
;   The opposite of TARGET2BJD; see description there.
;
;   Inverts TARGET2BJD with a Newton iteration using the analytic
;   derivative of the light travel time (the DZCDT output of
;   TARGET2BJD). The residual after each Newton step is bounded
;   analytically by (1/2)*max|d^2(z/c)/dt^2|*step^2, so for typical
;   orbits the loop exits after a single iteration (one Kepler solve
;   instead of ~3 for the old fixed-point iteration), while still
;   guaranteeing convergence to within TOL.
;
; INPUTS:
;   BJD_TDB     - A scalar or array of BJDs in TDB. Must be double
;                 precision.
;   INCLINATION - The inclination of the orbit
;   A           - The semi-major axis of the orbit (AU)
;   TP          - The time of periastron of the orbit (BJD_TARGET)
;   PERIOD      - The period of the orbit (days)
;   E           - Eccentricity of the orbit
;   OMEGA       - Argument of Periastron of the orbit (radians)
;   
; OPTIONAL INPUTS:
;   Q          - The mass ratio of the targets (M1/M2). If not
;                specified, an infinite mass ratio is assumed (M1 is
;                stationary at the barycenter) (8 ms effect for Hot
;                Jupiters).
;   TOL        - The tolerance, in days. The iterative procedure will
;                stop after the worst-case agreement is better than this.
;                Default = 1d-8 (1 ms).
;
; OPTIONAL KEYWORDS:
;   PRIMARY    - If set, the information comes from the position of
;                the primary (as in RV), and therefore the correction
;                will be the light travel time from the center of the
;                primary to the Barycenter -- analagous to the
;                difference between HJD and BJD in our solar system
;                (only ~8 ms for Hot Jupiters, but increasing with a).    
;                Otherwise, the correction will be the light
;                travel time from the smaller body to the barycenter
;                (as in transits) -- analagous to the difference
;                between JD and BJD in the Solar System.
;
;                NOTE: if Q is not specified and PRIMARY is, no
;                correction is applied.
;
; OUTPUTS:
;   BJD_TARGET - The time as it would flow in the Barycenter of the target.
;
; OPTIONAL OUTPUTS:
;   NITER      - The number of iterations (Kepler solves) required.
;
; LIMITATIONS:
;   We ignore the distance to the object (plane parallel waves), which
;   should have a similar effect as the distance plays in the BJD
;   correction (< 1 ms). We also ignore the systemic velocity, which
;   will compress/expand the period by a factor gamma/c.
;
; REVISION HISTORY:
; 2011/06: Written by Jason Eastman (OSU)
; 2026/08: Newton iteration with analytic residual bound; typically
;          converges in a single iteration (was ~3)
;-

function bjd2target, bjd_tdb, inclination=inclination, a=a, tp=tp, $
                     period=period,e=e, omega=omega, q=q, tol=tol, $
                     primary=primary,pars=pars, c=c, logname=logname, $
                     niter=niter

if n_elements(tol) eq 0 then tol = 1d-8 ;; 1 ms
if n_elements(c) eq 0 then cc = 173.144483d0 else cc = c ;; AU/day
bjd_target = bjd_tdb

;; semi-major axis of the displaced body about the barycenter, in units
;; of a -- must match the FACTOR logic in target2bjd
if n_elements(q) eq 0 then qq = !values.d_infinity else qq = q
if finite(qq) then begin
   if keyword_set(primary) then factor = 1d0/(1d0+qq) $ ;; a*factor = a1
   else factor = qq/(1d0+qq)                            ;; a*factor = a2
endif else if keyword_set(primary) then factor = 0d0 $  ;; no correction
else factor = 1d0

;; upper bound on |d^2(z/c)/dt^2| over the orbit (1/days) -- the peak
;; orbital acceleration, at periastron, divided by c
d2zcdt2max = max((2d0*!dpi/period)^2*a*factor/(cc*(1d0-e)^2))

niter = 0
;; Newton iteration to find the BJD_TARGET that corresponds to the BJD_TDB
;; typically completes in a single iteration
repeat begin

   target_new = target2bjd(bjd_target,inclination=inclination, a=a, tp=tp, $
                           period=period,e=e,omega=omega,q=q,primary=primary,$
                           c=c,dzcdt=dzcdt)

   ;; Newton step on f(t) = target2bjd(t) - bjd_tdb; f'(t) = 1 + d(z/c)/dt
   step = (bjd_tdb-target_new)/(1d0+dzcdt)
   bjd_target += step
   niter++

   if niter gt 100 then begin
      printandlog, string(inclination, a, tp, period, e, omega, format='("i=",f0.20,",a=",f0.20,",tp=",f0.20,",period=",f0.20,",e=",f0.20,",omega=",f0.20)'),logname
      printandlog, 'BJD2TARGET not converging; this is a problem usually associated with runaway Tc and Period. Especially if you have parallel tempering enabled, you should have loose, uniform priors on Period and Tc.',logname
      stop
   endif

;; the residual after a Newton step is at most (1/2)*|f''|*step^2
endrep until 0.5d0*d2zcdt2max*max(abs(step))^2 lt tol

return, bjd_target

end
    
