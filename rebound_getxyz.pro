;; this interfaces directly with the python rebound package to get the Nbody coordinates
;; of a list of planets
;; TIMES - BJD_TDB
;; MASS - NBODIES array of masses (msun)
;; PERIOD - NBODIES array of periods (days)
;; TP - NBODIES array of Times of periastron (BJD_TDB).
;; INC - NBODIES array of inclinations (radians).
;; ECC - NBODIES array of Times of eccentricities.
;; OMEGA - NBODIES array of arguments of periastron induced on the stellar orbit (radians)
;; BIGOMEGA - NBODIES array of Longitudes of the ascending node (radians).

function rebound_getxyz, times, mass, period, tp, inc, ecc, omega, bigomega, rstar=rstar, t0=t0

  if n_elements(rstar) eq 0 then rstar = 1d0  
  if n_elements(t0) eq 0 then t0 = times[0]

  times0 = times - t0
  
  ;; mean anomaly at the start of the simulation (absolute time t0,
  ;; simulation time 0). The central body (period 0) has none.
  mean_anom = dblarr(n_elements(period))
  orbiting = where(period gt 0d0)
  if orbiting[0] ne -1 then $
     mean_anom[orbiting] = (((t0 - tp[orbiting])/period[orbiting]) mod 1d0)*2d0*!dpi
  rebound = python.import('exofast_rebound')

  xyz = rebound.nbody(times0,mass,period,mean_anom,inc,ecc,omega,bigomega)

  ;; unit conversion
  constants = mkconstants()
  au_to_rstar = constants.au/(constants.rsun*rstar)
  au_per_day_to_m_per_s = constants.au/constants.day/constants.meter
  xyz[0:2,*,*] *= au_to_rstar            ;; au -> rstar
  xyz[3:5,*,*] *= au_per_day_to_m_per_s  ;; au/day -> m/s

  return, xyz

end

pro test_rebound

  times = dindgen(1000)/999d0 * 2470
  mass = [0.686d0,0.000888d0,0.490d0]
  period = [0d0,2.319545d0,247.16d0]
  tp = dblarr(3)*times[0]
  inc = [0d0,85.92*!dpi/180d0,89.82*!dpi/180.0]
  ecc = [0d0,0.307d0,0.089d0]
  omega = [0d0,-93d0*!dpi/180d0,-100d0*!dpi/180d0]
  bigomega = dblarr(3)


  
  xyz = rebound_getxyz(times, mass, period, tp, inc, ecc, omega, bigomega)

stop
  
end

pro test_rebound2

  nplanets = 2
  times = dindgen(1000)/999d0 * 10d0
  mass = [1d0,1d-7]
  period = [0d0,2.319545d0]
  tp = dblarr(nplanets)*times[0]
  inc = [0d0,85.92*!dpi/180d0]
  ecc = [0d0,0.307d0]
  omega = [0d0,-93d0*!dpi/180d0]
  bigomega = dblarr(nplanets)

  constants = mkconstants()
  G = constants.GMsun/constants.rsun^3*constants.day^2
  k = (2d0*!dpi*G/(period[1]*(mass[0]+mass[1])^2d0))^(1d0/3d0) * mass[1]*sin(inc[1])/sqrt(1d0-ecc[1]^2)*constants.rsun/constants.meter/constants.day ;; m/s

  
  xyz = rebound_getxyz(times, mass, period, tp, inc, ecc, omega, bigomega)

  modelrv = exofast_rv(times,tp[1],period[1],0d0,K,ecc[1],omega[1],slope=0d0)

  plot, times, modelrv,psym=3
  oplot, times, xyz[5,0,*],psym=3,color='0000ff'x
  print, max(abs(modelrv-xyz[5,0,*]))
  
stop
  
end

