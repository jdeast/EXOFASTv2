function exofast_bls, time, flux, minperiod=minperiod, maxperiod=maxperiod, $
                      nperiod=nperiod, nbins=nbins, maxfrac=maxfrac,plot=plot, $
                      powers=powers,t10=t10,t4=t4,t14=t14,depth=depth,ndx=ndx,$
                      periods=periods, tc=tc
     
nflux = n_elements(flux)
timespan = time[nflux-1]-time[0]

if n_elements(minperiod) eq 0 then minperiod = 0.5d
if n_elements(maxperiod) eq 0 then maxperiod = (1d1 < timespan)
if n_elements(nbins) eq 0 then nbins = 300d
if n_elements(maxfrac) eq 0 then maxfrac = 0.25d0

;; can't look for periods longer than the range
if maxperiod gt timespan then message, 'Period > Timespan'

if 0 then begin
;; this is something like the ideal period step from an information
;; content perspective, but it's really expensive
if n_elements(nperiod) eq 0 then begin
   periods = [minperiod]
   while periods[-1] lt maxperiod do begin
      ntran = timespan/periods[-1]
      dt = (periods[-1]*maxfrac)/(3d0*ntran)
      periods = [periods,periods[-1]+dt]
   endwhile
   nperiod = n_elements(periods)
endif
endif

if n_elements(nperiod) eq 0 then nperiod = 3d4

;; look for periods evenly spaced in frequency
minfreq = 1d0/maxperiod
maxfreq = 1d0/minperiod
freq = minfreq + (maxfreq-minfreq)*dindgen(nperiod)/(nperiod-1d0)
periods = reverse(1d0/freq)


maxdur = maxfrac*nbins + 1d0

;; the average time
tave = mean(time) 

zeroaveflux = flux-mean(flux) 
powers = dblarr(nperiod)
t10 = dblarr(nperiod)
t4 = dblarr(nperiod)
t14 = dblarr(nperiod)
depth = dblarr(nperiod)

for i=0L, nperiod-1 do begin

    ;; the phase of each time
    phase = (time mod periods[i])/periods[i]
    
    ;; get the total zero-averaged flux in each bin
    binflux = dblarr(nbins)
    hist = histogram(phase,nbins=nbins,min=0,max=(1d0-1d0/nbins),$
                     reverse_ind=R,locations=binphase)
    for j=0L, nbins-1 do $
       if R[j] ne R[j+1] then binflux[j] = total(zeroaveflux[R[R[j]:R[j+1]-1]])
    
    ;; extend the arrays to compare the boundaries
    hist = [hist,hist[0:maxdur]]
    binflux = [binflux,binflux[0:maxdur]]

    ;; for each phase (starting point)
    for j=0L, nbins-1 do begin
       
       ;; calculate the power at each trial duration
       s = total(binflux[j:j+maxdur-1],/cumulative)
       kk = total(hist[j:j+maxdur-1],/cumulative)
       pow = s^2/(nflux*(nflux-kk))

       ;; if it's the best bin for this period, save it
       maxpow = max(pow,ndx)
       if maxpow gt powers[i] then begin
          
          ;; calculate interesting bits about this power 
          ;; (transit duration, tc, depth)
          t0 = tave - (tave mod periods[i])
          
          t10[i] = t0 + binphase[j]*periods[i]
          t4[i] = t0 + binphase[(j+ndx) mod nbins]*periods[i]
          t14[i] = kk[ndx]/nflux*periods[i]
          depth[i] = -s[ndx]*nflux/(kk[ndx]*(nflux-kk[ndx]))
          powers[i] = maxpow
          
       endif
       
    endfor

endfor

;; the power is actually the sqrt
powers = sqrt(powers)

;; central transit times
tc = (t4+t10)/2d0
toohigh = where(t10 gt t4)
if toohigh[0] ne -1 then tc[toohigh] += periods[toohigh]/2d0

;; best period
maxpow = max(powers,ndx)
bestperiod = periods[ndx]

if keyword_set(plot) then begin

    !p.multi = [0,2]
    phase = (((time - tc[ndx]) mod periods[ndx])/periods[ndx] + 1.5d0) mod 1
    t1phase = 0.5d0 - t14[ndx]/(2d0*periods[ndx])
    t4phase = 0.5d0 + t14[ndx]/(2d0*periods[ndx])

    plot, phase, flux, psym=3, /ystyle, xtitle='Phase',ytitle='Normalized Flux'

    ;oplot, [0.5,0.5],[-9d9,9d9], color='0000ff'x          ;; mark Tc
    ;oplot, [-9d9,9d9],[1,1]                               ;; mark F0
    ;oplot, [-9d9,9d9],[1-depth[ndx],1-depth[ndx]]         ;; mark delta   
    ;oplot, [t1phase,t1phase],[-9d9,9d9], color='0000ff'x  ;; mark T1
    ;oplot, [t4phase,t4phase],[-9d9,9d9], color='0000ff'x  ;; mark T4

    ;; these are the coordinates of the best-fit box
    boxx = [0d0,t1phase,       t1phase,       t4phase,t4phase,1d0]
    boxy = [1d0,    1d0,1d0-depth[ndx],1d0-depth[ndx],    1d0,1d0]
    oplot, boxx, boxy, color='0000ff'x
    
    plot, periods, powers,xtitle='Period',ytitle='Power', /xlog, /xstyle, /ylog
    !p.multi=0

endif

return, bestperiod

end
