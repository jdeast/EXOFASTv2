;+
; NAME:
;   PLOTISOCHRONE
;
; PURPOSE: 
;   Computes and plots an isochrone (one age, one initfeh, all
;   masses) from EEP tracks (one mass, one initfeh, all ages). 
;
; CALLING SEQUENCE:
;    plotisochrone....
;
; INPUTS:
;    AGE     - The age of the system, in Gyr
;    INITFEH - The initial metalicity of the system
;
; OPTIONAL INPUTS:
;
;    TEFF    - An NSTARS array of effective temperatures. Used to
;              overplot the model stars when PLOTMODEL is set
;
;    RSTAR   - An NSTARS array of radii. Used to overplot the model
;              stars when PLOTMODEL is set
;
;    FEH     - An NSTARS array of current surface metalicity.
;
;    EEP     - An NSTARS array of EEPs. Used to overplot the model
;              stars when PLOTMODEL is set
;
;    MSTAR   - An NSTARS array of masses. Used to overplot the model
;              stars when PLOTMODEL is set
;
;    XRANGE  - A 2-element array specifying the min and max of the
;              isochrone plot's temperature (X) axis. Default is the
;              max/min of the ISOCHRONE_TEFF plus stars (not backwards
;              temperature scale to match standard isochrone
;              plots). Set either element to !values.d_nan to keep its
;              default.
;
;    YRANGE  - A 2-element array specifying the min and max of the
;              isochrone plot's logg (Y) axis. Default is the max/min
;              of the ISOCHRONE_LOGG plus stars (not backwards logg
;              scale to match standard isochrone plots). Set either
;              element to !values.d_nan to keep its default.
;
;    XSTYLE  - This is passed directly to PLOT when generating the
;              isochrone.
;
;    YSTYLE  - This is passed directly to PLOT when generating the
;              isochrone.
;
; OPTIONAL KEYWORDS:
;
;    PARSEC    - If set, uses PARSEC evolutionary models to make the
;                isochrone. Otherwise, it uses the default MIST
;                models.
;
;    PLOTMODEL - If set, overplots the star(s) on the isochrone.
;
;    CONNECT   - If set, draws a line between the points on the
;                isochrone and their corresponding stars.
;
;    LOG_STEP - If set, the code will sample the isochrone from 0.1 to
;               350 msun with 10000 logarithmic steps in mass. By
;               default, it will dymamically adjust the mass step to
;               correspond to steps of ~1.5 in EEP.
;
; OPTIONAL OUTPUTS:
;
;    ISOCHRONE_TEFF  - An array of temperatures for the isochrone
;
;    ISOCHRONE_LOGG  - An array of loggs for the isochrone
;
;    ISOCHRONE_MSTAR - An array of masses for the isochrone
;
;    ISOCHRONE_RSTAR - An array of radii for the isochrone
;
;    ISOCHRONE_EEP   - An array of EEPs for the isochrone
;
;    ISOCHRONE_AGE   - An array of ages for the isochrone. Note due to
;                      the assumption that the models are not perfect,
;                      the model age may not be exactly the input age
;
; MODIFICATION HISTORY
; 
;  2024/07 -- Create documentation, various bug fixes -- Jason Eastman (CfA)
;-
pro plotisochrone, age, initfeh, teff=teff, rstar=rstar, mstar=mstar, feh=feh, eep=eep, $
                   parsec=parsec, plotmodel=plotmodel, epsname=epsname, $
                   isochrone_teff=isochrone_teff, isochrone_logg=isochrone_logg, $
                   isochrone_mstar=isochrone_mstar, isochrone_rstar=isochrone_rstar, $
                   isochrone_age=isochrone_age, isochrone_eep=isochrone_eep,$
                   xrange=xrange, yrange=yrange,xstyle=xstyle,ystyle=ystyle, connect=connect, $
                   compute_only=compute_only,uteff=uteff,ulogg=ulogg,medteff=medteff, medlogg=medlogg

if n_elements(xrange) ne 2 then xrange = [0,0]+!values.d_nan
if n_elements(yrange) ne 2 then yrange = [0,0]+!values.d_nan

tol = 1d-12

;; default to the sun (this doesn't really matter)
if n_elements(teff) eq 0 then teff = 5788d0
if n_elements(rstar) eq 0 then rstar = 1d0
if n_elements(mstar) eq 0 then mstar = 1d0
if n_elements(feh) eq 0 then feh = 0d0
constants = mkconstants()
logg = alog10(mstar/(rstar^2)*constants.gravitysun)

minmass = 0.1d0
maxmass = 350d0
nmstar = 10000d0
dmdeep = 0

;; take steps in dmdt
if keyword_set(log_step) then begin
   ;; uniform in log10
   minlog = alog10(minmass)
   maxlog = alog10(maxmass)
   isochrone_mstar = 10d0^(minlog + dindgen(nmstar)/(nmstar-1)*(maxlog-minlog))
   isochrone_rstar = dblarr(nmstar)+!values.d_nan
   isochrone_teff = dblarr(nmstar)+!values.d_nan
   isochrone_logg = dblarr(nmstar)+!values.d_nan
   isochrone_age = dblarr(nmstar)+!values.d_nan
   isochrone_eep = dblarr(nmstar)+!values.d_nan
endif else begin
   isochrone_mstar = [-1]
   isochrone_rstar = [-1]
   isochrone_teff = [-1]
   isochrone_logg = [-1]
   isochrone_age = [-1]
   isochrone_eep = [-1]
   thismstar = minmass
endelse

for i=0L, nmstar-1 do begin

   if ~keyword_set(log_step) then begin
      thismstar += dmdeep*1.5d0 ;; take mass steps that roughly correspond to 1 EEP
   endif else begin
      thismstar = isochrone_mstar[i]
   endelse
   
   mineep = 1d0
   maxeep = 4000d0
   while abs(maxeep-mineep) gt tol do begin
      thiseep = (maxeep+mineep)/2d0

      ;; values infinitesimally over a boundary in the tracks will be NaN
      if abs(thiseep - round(thiseep)) lt tol then begin
         thiseep = round(thiseep)
         if abs(maxeep-mineep) lt 1d-5 then begin
            maxeep = thiseep
            mineep = thiseep
         endif
      endif         
         
      model_rstar=!values.d_nan
      model_teff=!values.d_nan
      model_age=!values.d_nan

      if keyword_set(parsec) then begin
         junk = massradius_parsec(thiseep,thismstar,initfeh,age,teff[0],rstar[0],feh[0],$
                                  parsec_rstar=model_rstar,parsec_teff=model_teff,parsec_age=model_age,/allowold)
      endif else begin
         junk = massradius_mist(thiseep,thismstar,initfeh,age,teff[0],rstar[0],feh[0],$
                                mistrstar=model_rstar,mistteff=model_teff,mistage=model_age,/allowold);,/verbose)
      endelse
      
      if finite(junk) then begin
         if model_age gt age then maxeep = thiseep $
         else mineep = thiseep
      endif else maxeep = thiseep
      
;      model_logg = alog10(thismstar/(model_rstar^2)*constants.gravitysun)
;      if thismstar gt 3.5516924957d0 then begin ; and thiseep ge 808d0 then begin
;         print, thismstar, mineep, maxeep, thiseep, model_teff, model_rstar, model_logg, model_age, age, dmdeep, format='(10(f0.10,x))'
;         wait, 0.3
;         stop
;      endif
      
   endwhile   
   model_logg = alog10(thismstar/(model_rstar^2)*constants.gravitysun)

   ;print, thismstar, thiseep, model_teff, model_rstar, model_logg, dmdeep, age, model_age, n_elements(isochrone_mstar)+1

   if keyword_set(log_step) then begin
      if ~finite(junk) or abs(age-model_age) gt 1d-6 then continue
      isochrone_teff[i] = model_teff
      isochrone_rstar[i] = model_rstar
      isochrone_age[i] = model_age
      isochrone_logg[i] = model_logg
      isochrone_eep[i] = thiseep
   endif else begin  
      ;; dynamic step

      ;; grids no longer cover these stars
      if ~finite(junk) or abs(age-model_age) gt 1d-5 or thismstar gt maxmass then break
            
      isochrone_mstar = [isochrone_mstar,thismstar]
      isochrone_teff = [isochrone_teff,model_teff]
      isochrone_rstar = [isochrone_rstar,model_rstar]
      isochrone_age = [isochrone_age,model_age]
      isochrone_logg = [isochrone_logg,model_logg]
      isochrone_eep = [isochrone_eep,thiseep]

      npoints = n_elements(isochrone_mstar) 
      if npoints lt 3 then dmdeep = 1d-2 $
      else if (isochrone_eep[npoints-1]-isochrone_eep[npoints-2]) le 0d0 then dmdeep = 1d-2 $
      else dmdeep = (isochrone_mstar[npoints-1]-isochrone_mstar[npoints-2])/(isochrone_eep[npoints-1]-isochrone_eep[npoints-2])

      ;; loop until we hit maxmass
      i=0L

   endelse
   
endfor

isochrone_teff = isochrone_teff[1:*]
isochrone_rstar = isochrone_rstar[1:*]
isochrone_age = isochrone_age[1:*]
isochrone_logg = isochrone_logg[1:*]
isochrone_eep = isochrone_eep[1:*]

if keyword_set(compute_only) then return

;isochrone_logg = alog10(isochrone_mstar/(isochrone_rstar^2)*constants.gravitysun)

ymin = max([isochrone_logg,logg],min=ymax) ;; plot range backwards
xmin = max([isochrone_teff,teff],min=xmax) ;; plot range backwards

;; plot ranges backwards
ymin = ceil(max(logg)*2d0)/2d0
ymax = floor(min(logg)*2d0)/2d0
xmin = ceil(max(teff)/1000d0)*1000d0
xmax = floor(min(teff)/1000d0)*1000d0

ymin = ceil(max([logg,isochrone_logg])*2d0)/2d0 < 6
ymax = floor(min([logg,isochrone_logg])*2d0)/2d0 > 3
xmin = ceil(max([teff,isochrone_teff])/1000d0)*1000d0 < 8000
xmax = floor(min([teff,isochrone_teff])/1000d0)*1000d0 > 2100

if finite(xrange[0]) then xmin=xrange[0]
if finite(xrange[1]) then xmax=xrange[1]
if finite(yrange[0]) then ymin=yrange[0]
if finite(yrange[1]) then ymax=yrange[1]

;; increase xrange so there are 4 equally spaced ticks that land on 100s
xticks = 3
xticksize = 1000d0
xmin = ceil(xmin/xticksize)*xticksize
xmax = floor(xmax/xticksize)*xticksize
repeat begin
   spacing = ceil((xmin-xmax)/3d0/xticksize)*xticksize
   if (xmin-xmax)/spacing ne xticks then begin
      xmin += xticksize
      xmax -= xticksize
   endif
endrep until (xmin-xmax)/spacing eq xticks
xminor = spacing/xticksize

;; prepare the plotting device
if keyword_set(epsname) then begin
   ;; astrobetter.com tip on making pretty IDL plots
   set_plot, 'PS'
   aspect_ratio=1
   xsize=10.5/1.5
   ysize=xsize/aspect_ratio
   !p.font=0
   device, filename=epsname, /color, bits=24,/encapsulated
   device, xsize=xsize,ysize=ysize
   loadct, 39, /silent
   red = 254
   symsize = 0.33
   xtitle=exofast_textoidl('T_{eff}')
   ytitle=exofast_textoidl('log g_*')
endif else begin
   window, 0, retain=2
   red = '0000ff'x
   symsize = 1
   xtitle='T_eff'
   ytitle='log g'
endelse

plot, isochrone_teff, isochrone_logg, xrange=[xmin,xmax], yrange=[ymin,ymax], $
      xstyle=1, xticks=xticks, xminor=xminor, xtitle=xtitle, ytitle=ytitle,ystyle=ystyle, xtickformat='(i)'

;; this overplots the input teff/logg and 
;; the nearest point on the isochrone
if keyword_set(plotmodel) then begin
   plotsym,0,/fill
   oplot, [teff], [logg], psym=8,symsize=0.5 ;; the model point

   nstars = n_elements(mstar)
   
   for i=0L, nstars-1 do begin
      if n_elements(eep) eq n_elements(mstar) then begin
         junk = min(abs(isochrone_eep-eep[i]),ndx)
      endif else begin
         junk = min(abs(isochrone_mstar-mstar[i]),ndx)
      endelse

      oplot, [isochrone_teff[ndx]], [isochrone_logg[ndx]], psym=2, color=red ;; overplot the time 
      if keyword_set(connect) then begin
         oplot, [isochrone_teff[ndx],teff[i]],[isochrone_logg[ndx],logg[i]],linestyle=1
      endif

      ;; plot the error bars
      if n_elements(medteff) eq nstars and n_elements(medlogg) eq nstars and $
         n_elements(uteff) eq 2*nstars and n_elements(ulogg) eq 2*nstars then begin

         oplot, [medteff[i]-uteff[0,i],medteff[i]+uteff[1,i]],[medlogg[i],medlogg[i]]
         oplot, [medteff[i],medteff[i]],[medlogg[i]-ulogg[0,i],medlogg[i]+ulogg[1,i]]
         
         ;; plot the bars on each end
         xebw = (xmax-xmin)/100d0
         yebw = (ymax-ymin)/100d0
         oplot, [medteff[i]-uteff[0,i],medteff[i]-uteff[0,i]],[medlogg[i]-yebw,medlogg[i]+yebw]
         oplot, [medteff[i]+uteff[1,i],medteff[i]+uteff[1,i]],[medlogg[i]-yebw,medlogg[i]+yebw]
         oplot, [medteff[i]-xebw,medteff[i]+xebw],[medlogg[i]-ulogg[0,i],medlogg[i]-ulogg[0,i]]
         oplot, [medteff[i]-xebw,medteff[i]+xebw],[medlogg[i]+ulogg[1,i],medlogg[i]+ulogg[1,i]]
      endif
      



   endfor
endif

if keyword_set(epsname) then begin
   !p.font=-1
   !p.multi=0
   device, /close
   device, encapsulated=0
endif

end
