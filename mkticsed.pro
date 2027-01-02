;+
; NAME:
;   STROM_CONV
; PURPOSE:
;    Translates stromgren color combinations from the catalog to
;    individual uvby magnitudes
; Modification 
;    2018-04-12: Jason Eastman, CfA
;                Renamed, documented, and cleaned up for distribution with EXOFASTv2
;
;-
function strom_conv,V,sigV,by,sigby,m1,sigm1,c1,sigc1,silent=silent,useticav=useticav

if n_params() lt 8 then begin
  print,'syntax: result=strom_conv(V,sigV,by,sigby,m1,sigm1,c1,sigc1)'
  retall
endif

y = V
b = V + by 
u = V + 3*by + 2*m1 + c1
v = V + 2*by + m1

sigy = sigV
sigb = sqrt(sigV^2 + sigby^2)
sigu = sqrt(sigV^2 + (3*sigby)^2 + (2*sigm1)^2 + sigc1^2)
sigv = sqrt(sigV^2 + (2*sigby)^2 + sigm1^2)

if not keyword_set(silent) then begin
  print,'uvby:',u,v,b,y
  print,'sig_uvby:',sigu,sigv,sigb,sigy
endif

return,[u,sigu,v,sigv,b,sigb,y,sigy]

end

;+
; NAME:
;   MKTICSED
;
; PURPOSE: 
;   Create the SED input file for EXOFASTv2 based on TICv8.2. It also
;   creates a minimal prior file that includes Gaia DR3 parallax,
;   upper limits from Galactic dust maps, and starting values for the
;   star from TICv8.2.
;
; CALLING SEQUENCE:
;   mkticsed, ticid [, PRIORFILE=, SEDFILE=, /FRANCE, RA=, DEC=]
; 
; INPUTS:
;
;  TICID - A string representing the numerical portion of the TICID
;          for your target. This can be retrived from EXOFOP.
;          https://exofop.ipac.caltech.edu/tess/
;
; OPTIONAL INPUTS:
;
;  PRIORFILE - The name of the output prior file. By default, it will
;              be TICID.priors
;  SEDFILE   - The name of the output SED file. By default, it will be
;              TICID.sed 
;  RA/DEC    - The right ascension and declination of the object, in
;              decimal degrees. If RA/DEC are provided, we find the
;              TICID closest to the provided RA/Dec. This can be
;              problematic for high proper motion stars or stars in
;              crowded fields, so it is strongly recommended to use
;              the TICID instead.
;
; OPTIONAL KEYWORDS:
;
;  FRANCE    - Use the FRANCE mirror when querying vizier. By default,
;              we use the CfA mirror. If you have long wait times or
;              odd errors, try using the FRANCE mirror.
;  
; EXAMPLES:
;
;  ;; make an sed and prior file for WASP-4:
;  mkticsed, '402026209', priorfile='wasp4.priors', sedfile='wasp4.sed'
;
; MODIFICATION HISTORY
; 
;  2023/02 -- Documented.
;-

pro mkticsed, ticid, priorfile=priorfile, sedfile=sedfile, $
              gaiaspfile=gaiaspfile, france=france, ra=ra, dec=dec, $
              apass=apass, galax=galex, ucac=ucac, merm=merm, $
              stromgren=stromgren, kepler=kepler, $
              tycho=tycho,dist=dist, logname=logname, outpath=outpath

;; observation epoch for catalog matching
gaiadr3_epoch = julday(1,1,2016)
gaiadr2_epoch = julday(7,1,2015)
gaiadr1_epoch = julday(1,1,2015)
tic82_epoch   = julday(1,1,2000) ;; based on Gaia DR2, but propagated to 2000
twomass_epoch = 2000.0d0 ;; observed from 1997-2001
wise_epoch    = 2015.0d0 ;; observed from 2009-2024

target = create_struct('mstar',!values.d_nan,$
                       'rstar',!values.d_nan,$
                       'teff',!values.d_nan,$
                       'feh',!values.d_nan,$
                       'parallax',!values.d_nan,$
                       'ra',!values.d_nan,$
                       'dec',!values.d_nan,$
                       'pmra',!values.d_nan,$
                       'pmdec',!values.d_nan,$
                       'rv',!values.d_nan,$
                       'epoch',!values.d_nan,$
                       'G',!values.d_nan,$
                       'bp',!values.d_nan,$
                       'rp',!values.d_nan,$
                       'J2M',!values.d_nan,$
                       'H2M',!values.d_nan,$
                       'K2M',!values.d_nan,$
                       'W1',!values.d_nan,$
                       'W2',!values.d_nan,$
                       'W3',!values.d_nan,$
                       'W4',!values.d_nan)
                       
if n_elements(outpath) eq 0 then outpath='./'
!except=0

;; for use without a license
if lmgr(/vm) or lmgr(/runtime) then begin
   par = command_line_args(count=numargs)
   
   ticid = strtrim(par[0],2)
   for i=0L, numargs-1 do begin
      if strpos(par[i],'=') ne -1 then begin
         entries = strsplit(par[i],'=',/extract)

         ;; replace environment variables with their values
         entries[1] = exofast_expand_path(entries[1])
         
         if strupcase(entries[0]) eq 'PRIORFILE' then priorfile = strtrim(entries[1],2)
         if strupcase(entries[0]) eq 'SEDFILE' then sedfile = strtrim(entries[1],2)
         if strupcase(entries[0]) eq 'GAIASPFILE' then gaiaspfile = strtrim(entries[1],2)
         if strupcase(entries[0]) eq 'FRANCE' then france = long(entries[1])
         if strupcase(entries[0]) eq 'RA' then ra = double(entries[1])
         if strupcase(entries[0]) eq 'DEC' then dec = double(entries[1])
         if strupcase(entries[0]) eq 'LOGNAME' then logname = strtrim(entries[1],2)
         if strupcase(entries[0]) eq 'OUTPATH' then outpath = strtrim(entries[1],2)
         if strupcase(entries[0]) eq 'APASS' then apass = long(entries[1])
         if strupcase(entries[0]) eq 'GALEX' then galex = long(entries[1])
         if strupcase(entries[0]) eq 'UCAC' then ucac = long(entries[1])
         if strupcase(entries[0]) eq 'MERM' then merm = long(entries[1])
         if strupcase(entries[0]) eq 'STROMGREN' then stromgren = long(entries[1])
         if strupcase(entries[0]) eq 'KEPLER' then kepler = long(entries[1])
         if strupcase(entries[0]) eq 'TYCHO' then tycho = long(entries[1])
         if strupcase(entries[0]) eq 'DIST' then dist = double(entries[1])
      endif
   endfor
endif

if keyword_set(france) then cfa = 0B $
else cfa = 1B

;; match RA/Dec to TICv8.2 (closest)
if n_elements(ra) ne 0 and n_elements(dec) ne 0 then begin
   printandlog, 'WARNING: querying by RA/Dec is less robust than querying by TIC ID and may lead to misidentification',logname
;   qtic = exofast_queryvizier('IV/38/tic',[ra,dec],2d0, /silent, /all, cfa=cfa)
   qtic = exofast_queryvizier('IV/39/tic82',[ra,dec],2d0, /silent, /all, cfa=cfa)
   if (size(qtic))[2] ne 8 then begin
      printandlog, 'No match to ' + string(ra,dec,format='(f0.8,",",f0.8)'), logname
      return
   endif
   minsep = min(qtic._r,ndx)
   ticid = qtic[ndx].tic
   printandlog, 'Matching TIC ID is ' + strtrim(ticid,2) + ' (' + strtrim(minsep,2) + '" away)', logname
endif

if n_elements(ticid) eq 0 then message, 'TICID is required'
ticid = strtrim(ticid,2) ;; allow long/int TIC IDs
if n_elements(priorfile) eq 0 then priorfile = filepath(ticid + '.priors',root_dir=outpath)
if n_elements(sedfile) eq 0 then sedfile = filepath(ticid + '.sed', root_dir=outpath)
if n_elements(gaiaspfile) eq 0 then gaiaspfile = filepath(ticid + '.Gaia.sed', root_dir=outpath)
if n_elements(dist) eq 0 then dist = 120d0
;dist = 120d0
galdist=dist

;; TIC ID is acceptable as ####, 'TIC####', 'tic####', or '####'
if strupcase(strmid(ticid,0,3<strlen(ticid))) eq 'TIC' then ticid = strmid(ticid,3,strlen(ticid))
   
;; query TICv8.2 for the TIC ID
if strtrim(long(ticid),2) eq ticid then begin
   qtic = Exofast_Queryvizier('IV/39/tic82','TIC ' + strtrim(ticid,2),/allcolumns,cfa=cfa)
   if (size(qtic))[2] ne 8 then begin
      printandlog, 'No match to ' + strtrim(ticid,2), logname
      printandlog, 'The CfA Vizier mirror may be down',logname
      printandlog, 'Check for typos, set /FRANCE to use the french mirror, or try again later',logname
      return
   endif
endif else begin
   ;; query by supplied name (less robust)
   printandlog, 'WARNING: querying by name is less robust than querying by TIC ID and may lead to misidentification', logname
;   qtic = Exofast_Queryvizier('IV/38/tic',ticid,2d0,/allcolumns,cfa=cfa)
   qtic = Exofast_Queryvizier('IV/39/tic82',ticid,2d0,/allcolumns,cfa=cfa)
   qgaia = Exofast_Queryvizier('I/345/gaia2',ticid,2d0,/allcolumns,cfa=cfa)   

   if (size(qgaia))[2] ne 8 then begin
      message, 'no matching star found. try using the TIC ID directly'
   endif
   
   sorted = sort(qgaia.gmag)

   nstars = n_elements(qgaia)
   if strpos(ticid,'B') eq (strlen(ticid)-1) and nstars ge 2 then begin
      gaiaid = qgaia[sorted[1]].source
   endif else gaiaid = qgaia[sorted[0]].source
   match = where(qtic.gaia eq gaiaid)
   if match[0] eq -1 then message, 'no matching star found. try using the TIC ID directly'
   qtic = qtic[match]

   ticid = strtrim(qtic.tic,2)
   printandlog, 'Matching TIC ID is ' + strtrim(ticid,2), logname
endelse

if (size(qtic))[2] ne 8 then begin
   printandlog, 'No match to ' + strtrim(ticid,2), logname
;   printandlog, 'Sometimes the CfA Vizier mirror is down',logname
;   printandlog, 'Use the TIC ID to disambiguate the source, set /FRANCE to use the french mirror, or try again later',logname
   return
endif

match = (where(qtic.tic eq ticid))[0]
if match eq -1 then begin
   printandlog, 'No match to ' + strtrim(ticid,2), logname
   return
endif

;; prior file
openw, priorlun, priorfile, /get_lun
printf, priorlun, '#### TICv8.2 ####'

;; warn user if this object is a duplicate
if qtic[match].disp eq 'SPLIT' or qtic[match].disp eq 'DUPLICATE' then begin
   printf, priorlun, '# WARNING: disposition in TICv8.2 is ' + qtic[match].disp
   duplicate_id = qtic[match].m_tic
   ;; do I need to use both IDs? Maybe that's what split means?
   ;; need to read and understand this paper: https://arxiv.org/pdf/2108.04778.pdf
   if duplicate_id ne '-1' then begin
      printf, priorlun, '# WARNING: Using TIC ID of duplicate (' + strtrim(duplicate_id,2) + ')'
      match = (where(qtic.tic eq duplicate_id))[0]
   endif
endif

qtic = qtic[match]
star = [qtic.raj2000,qtic.dej2000]

if finite(qtic.mass) and finite(qtic.rad) and finite(qtic.teff) then begin
   ;; require all three. starting hybrid
   ;; values is less robust than starting at solar
   printf, priorlun, qtic.mass, format='("mstar",x,f0.2)'
   printf, priorlun, qtic.rad, format='("rstar",x,f0.2)'
   printf, priorlun, qtic.teff, format='("teff",x,i5)'
endif

;; use the TICv8 prior on metallicity if available
feh = qtic._m_h_
;; this order preserves NaN, sets floor of 0.08
ufeh = 0.08d0 > qtic.e__m_h_ 
if finite(feh) and finite(ufeh) then begin
   printf, priorlun, feh, ufeh, format='("feh",x,f0.5,x,f0.5)'
endif

;; extinction prior 
;; Use TICv8 Gaussian prior if availble
;; upper limit from the Schlegel dust map if not
av = qtic.e_b_v*3.1d0
uav = (0.02d0 > qtic.s_e_b_v)*3.1d0
if finite(av) and finite(uav) and keyword_set(useticav) then begin
   printf, priorlun, av, uav, format='("av",x,f0.5,x,f0.5)'
   printf, priorlun, '##############'
endif else begin
   printf, priorlun, '##############'
   junk = getavprior(ra=qtic.raj2000, dec=qtic.dej2000, line=line)
   printf, priorlun, line
endelse

;if finite(qtic.teff) then printf, priorlun, qtic.teff, format='("teff",x,i5)'

;; open the SED file for writing
fmt = '(a13,x,f9.6,x,f0.6,x,f0.6)'
openw, lun, sedfile, /get_lun
printf, lun, '# bandname magnitude used_errors catalog_errors'

;; warn user if this object is a duplicate
if qtic.disp eq 'SPLIT' or qtic.disp eq 'DUPLICATE' then begin
   printf, lun, '# WARNING: disposition in TICv8.2 is ' + qtic.disp
endif

;; warn the user if this target appears in the Washington Double Star catalog
qwds = Exofast_Queryvizier('B/wds/wds','TIC ' + ticid,2d0,/allcolumns,cfa=cfa)
if (size(qwds))[2] eq 8 then begin
   printf, lun, '# WARNING: this star appears in the Washington Double Star catalog'
   printf, lun, '# WARNING: this star is a visual binary with separation ' + strtrim(qwds.sep2,2)
   printf, lun, '# WARNING: unresolved, unmodeled photometry will bias the SED and the whole fit'
endif

;; use the Gaia ID to query the Gaia catalog
gaiaid = qtic.gaia
qgaia=Exofast_Queryvizier('I/345/gaia2',star,dist/60.,/silent,cfa=cfa,/all)
dr2str = ''
if (size(qgaia))[2] eq 8 then begin
   
   match = where(qgaia.source eq gaiaid,nmatch)
   if nmatch gt 1 then begin
      sep = angsep(qtic.raj2000*!dpi/180d0,qtic.dej2000*!dpi/180d0,qgaia[match].ra_icrs*!dpi/180d0, qgaia[match].de_icrs*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      minsep = min(sep,ndx)
      match = match[ndx]
   endif
   match = match[0]
      
   if match ne -1 then begin
      qgaia = qgaia[match]
      
      if finite(qgaia.plx) and finite(qgaia.e_plx) and qgaia.plx gt 0d0 then begin
         ;; gaia parallax prior 
         ;; with Stassun & Torres correction
;         printf, priorlun, qgaia.plx + 0.082d0, sqrt(qgaia.e_plx^2 + 0.033d0^2), format='("parallax",x,f0.5,x,f0.5)'
         ;; with Lindegren+ 2018 correction
         k = 1.08d0
         if qgaia.gmag le 13d0 then begin
            sigma_s = 0.021d0
         endif else begin
            sigma_s = 0.043d0
         endelse
         printf, priorlun, "# NOTE: the Gaia DR2 parallax (" + strtrim(qgaia.plx,2) + ") and uncertainty (" + strtrim(qgaia.e_plx,2) + ") has been corrected as prescribed in Lindegren+ (2018)"
         corrected_plx = qgaia.plx + 0.030d0
         if corrected_plx gt 0d0 then begin
            dr2str = string(corrected_plx, sqrt((k*qgaia.e_plx)^2 + sigma_s^2), format='("parallax",x,f0.5,x,f0.5)')
            printf, priorlun, '#' + dr2str
            target.parallax = corrected_plx 
         endif else begin
            printf, priorlun, '# WARNING: Negative parallax is not allowed. This is the corrected (but disallowed) parallax'
            printf, priorlun, corrected_plx, sqrt((k*qgaia.e_plx)^2 + sigma_s^2), format='("#parallax",x,f0.5,x,f0.5)'
            upperlimit = corrected_plx + 3d0*sqrt((k*qgaia.e_plx)^2 + sigma_s^2)
            if upperlimit gt 1d-3 then begin
               printf, priorlun, '# Applying a 3-sigma upper limit instead'
               printf, priorlun, upperlimit, format='("#parallax 0.001 -1 0 ",f0.5)'
            endif else begin
               printf, priorlun, '# 3-sigma upper limit is still negative, ignoring parallax'
            endelse
         endelse
      endif      

      if qgaia.gmag gt -9 and finite(qgaia.e_gmag) and (qgaia.e_gmag lt 1d0) then printf,     lun,'#        Gaia',qgaia.gmag,max([0.02d,qgaia.e_gmag]),qgaia.e_gmag, format=fmt
      if qgaia.bpmag gt -9 and finite(qgaia.e_bpmag) and (qgaia.e_bpmag lt 1d0) then printf,  lun,'#      GaiaBP',qgaia.bpmag,max([0.02d,qgaia.e_bpmag]),qgaia.e_bpmag, format=fmt
      if qgaia.rpmag gt -9 and finite(qgaia.e_rpmag)  and (qgaia.e_rpmag lt 1d0) then printf, lun,'#      GaiaRP',qgaia.rpmag,max([0.02d,qgaia.e_rpmag]),qgaia.e_rpmag, format=fmt

   endif
endif

;qgaia3=Exofast_Queryvizier('I/350/gaiaedr3',star,dist/60.,/silent,cfa=cfa,/all) ;; EDR3
qgaia3=Exofast_Queryvizier('I/355/gaiadr3',star,dist/60.,/silent,cfa=cfa,/all) ;; DR3
if (size(qgaia3))[2] eq 8 then begin  

   match = where(qgaia3.source eq gaiaid,nmatch)
   if nmatch gt 0 then begin
      sep = angsep(qtic.raj2000*!dpi/180d0,qtic.dej2000*!dpi/180d0,qgaia3[match].ra_icrs*!dpi/180d0, qgaia3[match].de_icrs*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      minsep = min(sep,ndx)
      match = match[ndx]
   endif else minsep = 0d0
   match = match[0]

   ;; TICv8.2 didn't match. Can I do better?
   if match eq -1 or minsep gt 30d0 then begin
      sep = angsep(qtic.raj2000*!dpi/180d0,qtic.dej2000*!dpi/180d0,qgaia3.ra_icrs*!dpi/180d0, qgaia3.de_icrs*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      minsep = min(sep,match)
      if minsep gt 1d0 then match = -1 ;; motion between DR2 (TICv8.2) and DR3 should be small (epoch 2015.5 to 2016.0)
      if match ne -1 then begin
         printf, lun, "# TICv8.2 didn't match DR3. Using star at minimum separation (" + strtrim(minsep,2) + '")'
      endif
   endif

   if match ne -1 then begin
      qgaia3 = qgaia3[match]

      printf, lun, "# Gaia DR3 RUWE = " + strtrim(qgaia3.ruwe,2)
      printf, lun, "# RUWE is the renormalized sqrt(chi^2/dof) of the astrometric fit." 
      printf, lun, "# A value above 1.4 is a strong indication of stellar multiplicity"
      
      if finite(qgaia3.plx) and finite(qgaia3.e_plx) and qgaia3.plx gt 0d0 then begin

         phot_g_mean_mag = qgaia3.gmag 
         nu_eff_used_in_astrometry = qgaia3.nueff
         pseudocolor = qgaia3.pscol
         ecl_lat = qgaia3.elat
         astrometric_params_solved = qgaia3.solved

         ;; is the EDR3 error below the floor? If so, round up
;         if qgaia3.e_plx lt 0.03d0 then begin
;            printf, priorlun, "# NOTE: the Gaia EDR3 parallax error (" + strtrim(qgaia3.e_plx,2) + ") has been rounded up to 30 uas to account for systematic floors described in Lindegren+ 2021"
;            uplx = 0.03d0
;         endif else uplx = qgaai3.e_plx

         ;; add 0.01 mas error in quadrature to account for systematics
         uplx = sqrt(qgaia3.e_plx^2 + 0.01d0^2)

         ;; is it within range of the Lindegren+ 2021 prescription?
         if ( (astrometric_params_solved eq 31 and nu_eff_used_in_astrometry ge 1.1d0 and nu_eff_used_in_astrometry le 1.9d0) or $
              (astrometric_params_solved eq 95 and pseudocolor ge 1.24d0 and pseudocolor le 1.72d0)) and $
            phot_g_mean_mag ge 6d0 and phot_g_mean_mag le 21d0 then begin
            zpt = get_zpt(phot_g_mean_mag, nu_eff_used_in_astrometry, pseudocolor, ecl_lat, astrometric_params_solved)
            printf, priorlun, "# NOTE: the Gaia DR3 parallax (" + strtrim(qgaia3.plx,2) + ") has been corrected by subtracting " + strtrim(zpt,2) + " mas as prescribed in Lindegren+ 2021"
            printf, priorlun, "# NOTE: the Gaia DR3 parallax uncertainty (" + strtrim(qgaia3.e_plx,2) + ") has been added in quadrature with 0.01 to account for remaining systematic residuals"
            printf, priorlun, qgaia3.plx-zpt, uplx, format='("parallax",x,f0.5,x,f0.5)'            
            target.parallax = qgaia3.plx-zpt
            printf, priorlun, 1d3/qgaia3.plx, format='("distance",x,f0.5)'
         endif else begin
            printf, priorlun, "# NOTE: the Gaia DR3 parallax could not be corrected and is raw from the catalog"
            printf, priorlun, qgaia3.plx, uplx, format='("parallax",x,f0.5,x,f0.5)'
            target.parallax = qgaia3.plx
            printf, priorlun, 1d3/qgaia3.plx, format='("distance",x,f0.5)'
         endelse

         ;; to propagate coordinates to different catalog epochs
         target.ra = qgaia3.ra_icrs
         target.dec = qgaia3.de_icrs
         target.pmra = qgaia3.pmra
         target.pmdec = qgaia3.pmde
         target.epoch = julday(1,1,2016);julday(1,1,fix(qgaia3.epoch)) + (qgaia3.epoch - fix(qgaia3.epoch))*365.25
         target.rv = qgaia.rv
         
      endif else if dr2str ne '' then begin
         printf, priorlun, "# DR3 parallax unavailable. Using DR2 parallax"
         printf, priorlun, dr2str
         printf, priorlun, 1d3/corrected_plx, format='("distance",x,f0.5)'
      endif

      if qgaia3.gmag gt -9 and finite(qgaia3.e_gmag) and (qgaia3.e_gmag lt 1d0)  then printf, lun,'Gaia_G_EDR3',qgaia3.gmag,max([0.02d,qgaia3.e_gmag]),qgaia3.e_gmag, format=fmt
      if qgaia3.bpmag gt -9 and finite(qgaia3.e_bpmag) and (qgaia3.e_bpmag lt 1d0) then printf, lun,'Gaia_BP_EDR3',qgaia3.bpmag,max([0.02d,qgaia3.e_bpmag]),qgaia3.e_bpmag, format=fmt
      if qgaia3.rpmag gt -9 and finite(qgaia3.e_rpmag) and (qgaia3.e_rpmag lt 1d0) then printf, lun,'Gaia_RP_EDR3',qgaia3.rpmag,max([0.02d,qgaia3.e_rpmag]),qgaia3.e_rpmag, format=fmt      

      ;; populate for 
      if qgaia3.gmag gt -9 and finite(qgaia3.e_gmag) and (qgaia3.e_gmag lt 1d0) then target.G = qgaia3.gmag
      if qgaia3.bpmag gt -9 and finite(qgaia3.e_bpmag) and (qgaia3.e_bpmag lt 1d0) then target.bp = qgaia3.bpmag
      if qgaia3.rpmag gt -9 and finite(qgaia3.e_rpmag) and (qgaia3.e_rpmag lt 1d0) then target.rp = qgaia3.rpmag

   endif else if dr2str ne '' then begin
      printf, priorlun, "# DR3 parallax unavailable. Using DR2 parallax"
      printf, priorlun, dr2str
      printf, priorlun, 1d3/corrected_plx, format='("distance",x,f0.5)'
   endif      
endif else if dr2str ne '' then begin
   printf, priorlun, "# DR3 parallax unavailable. Using DR2 parallax"
   printf, priorlun, dr2str
   printf, priorlun, 1d3/corrected_plx, format='("distance",x,f0.5)'
endif

;; Gaia spectrophotometry
qgaiasp=Exofast_Queryvizier('I/355/xpsample',star,dist/60.,/silent,cfa=cfa,/all)
if (size(qgaiasp))[2] eq 8 then begin
   match = where(qgaiasp.source eq gaiaid)
   if match[0] ne -1 then begin
      ;; Gaia lambda in nm, Gaia flux in W/m^2/Hz
      ;; SED plot in microns, erg/s/cm^2
      ;; interpolate onto atmosphere wavelength scale now?
      flux = qgaiasp[match].flux*1d3*qgaiasp[match].lambda ;; W/m^2/Hz -> erg/s/cm^2
      fluxerr = qgaiasp[match].e_flux*1d3*qgaiasp[match].lambda ;; W/m^2/Hz -> erg/s/cm^2
      lambda = qgaiasp[match].lambda/1d3 ;; nm -> um
      exofast_forprint, lambda, flux, fluxerr, $
                        textout=gaiaspfile,/nocomment,format='(f5.3,x,e12.6,x,e12.6)'
   endif
endif

;; use the 2MASS ID to query the 2MASS catalog
tmassid = qtic._2mass
q2mass=Exofast_Queryvizier('II/246/out',star,dist/60.,/silent,cfa=cfa,/all)
if (size(q2mass))[2] eq 8 then begin

   match = where(q2mass._2mass eq tmassid,nmatch)
   if nmatch gt 0 then begin
      sep = angsep(qtic.raj2000*!dpi/180d0, qtic.dej2000*!dpi/180d0, q2mass[match].raj2000*!dpi/180d0, q2mass[match].dej2000*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      minsep = min(sep,ndx)
      match = match[ndx]
   endif else minsep = 0d0
   match = match[0]

   ;; TICv8.2 didn't match. Can I do better?
   if match eq -1 or minsep gt 30d0 then begin
      if finite(target.ra) and finite(target.dec) and finite(target.pmra) and finite(target.pmdec) then begin
         ;; motion between Gaia DR3 (2016) and 2MASS (1997) could be large, propagate it
         if finite(target.rv) then rv = target.rv $
         else rv = 0d0
         if finite(target.parallax) then plx = target.parallax $
         else plx = 0d0         
         datearr = strsplit(q2mass[0].date,'-',/extract)
         epoch = julday(datearr[1],datearr[2],datearr[0])
         propagate_coords, target.ra, target.dec, target.pmra, target.pmdec, target.epoch, epoch, ra, dec, rad_vel_0=rv, parallax_0=plx
      endif else begin
         ra = qtic.raj2000
         dec = qtic.dej2000
      endelse

      sep = angsep(ra*!dpi/180d0,dec*!dpi/180d0,q2mass.raj2000*!dpi/180d0, q2mass.dej2000*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      minsep = min(sep,match)

      if minsep gt 2d0 then match = -1 
      if match ne -1 then begin
         printf, lun, "# TICv8.2 didn't match 2MASS. Using star at minimum separation (" + strtrim(minsep,2) + '")'
      endif
   endif
   
   if match ne -1 then begin
      q2mass = q2mass[match]
      if q2mass.Jmag gt -9 and (q2mass.e_Jmag lt 1d0) then printf, lun,'J2M',q2mass.Jmag,max([0.02d,q2mass.e_Jmag]),q2mass.e_Jmag, format=fmt
      if q2mass.Hmag gt -9 and (q2mass.e_Hmag lt 1d0) then printf, lun,'H2M',q2mass.Hmag,max([0.02d,q2mass.e_Hmag]),q2mass.e_Hmag, format=fmt
      if q2mass.Kmag gt -9 and (q2mass.e_Kmag lt 1d0) then begin
         printf, lun,'K2M',q2mass.Kmag,max([0.02d,q2mass.e_Kmag]),q2mass.e_Kmag, format=fmt
         ;; include the 
         printf, priorlun,'# Apparent 2MASS K magnitude for the Mann relation'
         printf, priorlun,'appks',q2mass.Kmag,max([0.02d,q2mass.e_Kmag]), format='(a5,x,f9.6,x,f0.6)'
         target.K2M = q2mass.Kmag
      endif

      if q2mass.Jmag gt -9 and (q2mass.e_Jmag lt 1d0) then target.J2M = q2mass.Jmag
      if q2mass.Hmag gt -9 and (q2mass.e_Hmag lt 1d0) then target.H2M = q2mass.Hmag
           
   endif
endif

;; use the WISE ID to query the wise catalog
wiseid = qtic.wisea
qwise=Exofast_Queryvizier('II/328/allwise',star,dist/60.,/silent,cfa=cfa)
if (size(qwise))[2] eq 8 then begin
   match = (where(qwise.allwise eq wiseid))[0]

   ;; can I find a match where TICv8.2 failed?
   if match eq -1 then begin
      mindmag = min(abs(q2mass.Kmag-qwise.w1mag),match)
      sep = angsep(qtic.raj2000*!dpi/180d0,qtic.dej2000*!dpi/180d0,qwise.raj2000*!dpi/180d0, qwise.dej2000*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      if mindmag gt 0.5 or sep[match] gt 15d0 then match = -1 ;; motion between TICv8.2 and WISE should be ~small? (epoch 2009-2024 to 2015.5)
      if match ne -1 then begin
         printf, lun, "# TICv8.2 didn't match WISE. Using star at minimum separation (" + strtrim(sep[match],2) + '")'
      endif
   endif
   
   if match ne -1 then begin
      qwise = qwise[match]
      if qwise.w1mag gt -9 and finite(qwise.e_w1mag) and (qwise.e_w1mag lt 1d0) then printf, lun,'WISE1',qwise.w1mag,max([0.03d,qwise.e_w1mag]),qwise.e_w1mag, format=fmt
      if qwise.w2mag gt -9 and finite(qwise.e_w2mag) and (qwise.e_w2mag lt 1d0) then printf, lun,'WISE2',qwise.w2mag,max([0.03d,qwise.e_w2mag]),qwise.e_w2mag, format=fmt
      if qwise.w3mag gt -9 and finite(qwise.e_w3mag) and (qwise.e_w3mag lt 1d0) then printf, lun,'WISE3',qwise.w3mag,max([0.03d,qwise.e_w3mag]),qwise.e_w3mag, format=fmt
      if qwise.w4mag gt -9 and finite(qwise.e_w4mag) and (qwise.e_w4mag lt 1d0) then printf, lun,'WISE4',qwise.w4mag,max([0.10d,qwise.e_w4mag]),qwise.e_w4mag, format=fmt

      if qwise.w1mag gt -9 and finite(qwise.e_w1mag) and (qwise.e_w1mag lt 1d0) then target.W1 = qwise.w1mag
      if qwise.w2mag gt -9 and finite(qwise.e_w2mag) and (qwise.e_w2mag lt 1d0) then target.W2 = qwise.w2mag
      if qwise.w3mag gt -9 and finite(qwise.e_w3mag) and (qwise.e_w3mag lt 1d0) then target.W3 = qwise.w3mag
      if qwise.w4mag gt -9 and finite(qwise.e_w4mag) and (qwise.e_w4mag lt 1d0) then target.W4 = qwise.w4mag
   endif
endif

;; use the Tycho ID to query the Stromgren catalog to get a metalicity prior
if ~finite(feh) or ~finite(ufeh) then begin
   tycid = qtic.tyc
   qpaunzen15=Exofast_Queryvizier('J/A+A/580/A23/catalog',star,dist/60.,/silent,/all,cfa=cfa)
   if (size(qpaunzen15))[2] eq 8 then begin
      paunzentycid = string(qpaunzen15.tyc1,qpaunzen15.tyc2,qpaunzen15.tyc3,format='(i04,"-",i05,"-",i01)')
      match = (where(paunzentycid eq tycid))[0]
      if match ne -1 then begin
         qpaunzen15 = qpaunzen15[match]
         
         ;; don't use these for the SED (?)
         if 0 then begin
            ubvymags=strom_conv(qpaunzen15.vmag,max([0.01d,qpaunzen15.e_vmag]),$
                                qpaunzen15.b_y,max([0.02d,qpaunzen15.e_b_y]),$
                                qpaunzen15.m1,max([0.02d,qpaunzen15.e_m1]),$
                                qpaunzen15.c1,max([0.02d,qpaunzen15.e_c1]),/silent)
            printf, lun, '# Stromgren photometry, Paunzen, 2015'
            printf, lun, '# http://adsabs.harvard.edu/abs/2015A%26A...580A..23P'
            
            if (ubvymags(0) gt -9) and (ubvymags(1) lt 1d0) then printf, lun,'uStr',ubvymags(0),max([0.02d,ubvymags(1)]),ubvymags(1), format=fmt
            if (ubvymags(2) gt -9) and (ubvymags(3) lt 1d0) then printf, lun,'vStr',ubvymags(2),max([0.02d,ubvymags(3)]),ubvymags(3), format=fmt
            if (ubvymags(4) gt -9) and (ubvymags(5) lt 1d0) then printf, lun,'bStr',ubvymags(4),max([0.02d,ubvymags(5)]),ubvymags(5), format=fmt
            if (ubvymags(6) gt -9) and (ubvymags(7) lt 1d0) then printf, lun,'yStr',ubvymags(6),max([0.02d,ubvymags(7)]),ubvymags(7), format=fmt
         endif
         
         b_y = qpaunzen15.b_y
         m1 = qpaunzen15.m1
         c1 = qpaunzen15.c1
         
         ;; metalicity prior from Cassegrande+ 2011 (solar neighborhood)
         if b_y gt 0.23d0 and b_y lt 0.63d0 and $
            m1 gt 0.05d0 and m1 le 0.68d0 and $
            c1 gt 0.13d0 and c1 le 0.60d0 then begin
            
            ;; Cassegrande+ 2011, eq 2
            feh = 3.927d0*alog10(m1) - 14.459d0*m1^3 - 5.394d0*b_y*alog10(m1) + $
                  36.069d0*b_y*m1^3 + 3.537d0*c1*alog10(m1) - $
                  3.500d0*m1^3*c1 + 11.034d0*b_y - 22.780d0*b_y^2 + $
                  10.684d0*c1 - 6.759d0*c1^2 - 1.548d0
            ufeh = 0.10d0
            
            printf, lun, '# Stromgren photometry, Paunzen, 2015'
            printf, lun, '# http://adsabs.harvard.edu/abs/2015A%26A...580A..23P'
            printf, priorlun, '# Cassegrande+ 2011, eq 2'
            printf, priorlun, feh, ufeh, format='("feh",x,f0.5,x,f0.5)'
         endif else if b_y gt 0.43d0 and b_y lt 0.63d0 and $
            m1 gt 0.07d0 and m1 le 0.68d0 and $
            c1 gt 0.16d0 and c1 le 0.49d0 then begin
            
            ;; Cassegrande+ 2011, eq 3
            feh = -0.116d0*c1 - 1.624d0*c1^2 + 8.955d0*c1*b_y + $
                  42.008d0*b_y - 99.596d0*b_y^2 + 64.245d0*b_y^3 + $
                  8.928d0*c1*m1 + 17.275d0*m1 - 48.106d0*m1^2 + $
                  45.802d0*m1^3 - 8.467d0
            ufeh = 0.12d0
            printf, lun, '# Stromgren photometry, Paunzen, 2015'
            printf, lun, '# http://adsabs.harvard.edu/abs/2015A%26A...580A..23P' 
            printf, priorlun, '# Cassegrande+ 2011, eq 3'
            printf, priorlun, feh, ufeh, format='("feh",x,f0.5,x,f0.5)'
         endif      
         
      endif
   endif
endif

;; we can do better than -5 < [Fe/H]_0 < +0.5
if ~finite(feh) or ~finite(ufeh) then begin
;   printf, priorlun, '# Cassegrande+ 2011, Table 1'
;   feh = -0.06d0
;   ufeh = 0.25d0
   
   printf, priorlun, '# wide Gaussian prior'
   feh = 0d0
   ufeh = 1d0
   printf, priorlun, feh, ufeh, format='("feh",x,f0.5,x,f0.5)'
endif

;; get GALEX -- by default, skip; models are unreliable here
qgalex=Exofast_Queryvizier('II/312/ais',star,galdist/60d0,/silent,/all,cfa=cfa)
if long(tag_exist(qgalex,'fuv',/quiet)) ne 0L then begin
   printf, lun, '# Galex DR5, Bianchi+ 2011'
   printf, lun, '# http://adsabs.harvard.edu/abs/2011Ap%26SS.335..161B'
   printf, lun, '# Atmospheric models are generally untrustworthy here, and including UV photometry may bias the fit'
   printf, lun, '# Matching is done by nearest neighbor with ~10% failure rate'
   if n_elements(qgalex) gt 1 then begin
      printandlog,'Warning: More than 1 GALEX source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 GALEX source found; using nearest one only.'
      junk = min(qgalex._r,m)
      qgalex=qgalex[m]
   endif
   if qgalex.fuv gt -99 and finite(qgalex.e_fuv) then begin
      line = string('galFUV',qgalex.fuv,max([0.1d,qgalex.e_fuv]),qgalex.e_fuv, format=fmt) 
      if keyword_set(galex) then printf, lun, line $
      else printf, lun, '#' + line
   endif
   if qgalex.nuv gt -99 and finite(qgalex.e_nuv) then begin
      line = string('galNUV',qgalex.nuv,max([0.1d,qgalex.e_nuv]),qgalex.e_nuv, format=fmt)
      if keyword_set(galex) then printf, lun,line $
      else printf, lun, '#' + line
   endif
endif else qgalex={fuv_6:-99.,nuv_6:-99.}

; Tycho-2
qtyc2=Exofast_Queryvizier('I/259/TYC2',star,dist/60.,/silent,/all,cfa=cfa)
if long(tag_exist(qtyc2,'BTMAG',/quiet)) ne 0L then begin
   printf, lun, '# Tycho catalog, Hoeg+ 2000'
   printf, lun, '# http://adsabs.harvard.edu/abs/2000A%26A...355L..27H'
   printf, lun, '# Matching is done by nearest neighbor with ~10% failure rate'
   if n_elements(qtyc2) gt 1 then begin
      printandlog,'Warning: More than 1 Tycho-2 source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 Tycho-2 source found; using nearest one only.'
      junk = min(qtyc2._r,m)
      qtyc2=qtyc2[m]
   endif
   if keyword_set(tycho) then comment = '' else comment = '#          '
   if qtyc2.btmag gt -9 and finite(qtyc2.e_btmag) then printf, lun,comment+'BT',qtyc2.btmag,max([0.02d,qtyc2.e_btmag]),qtyc2.e_btmag, format=fmt
   if qtyc2.vtmag gt -9 and finite(qtyc2.e_vtmag) then printf, lun,comment+'VT',qtyc2.vtmag,max([0.02d,qtyc2.e_vtmag]),qtyc2.e_vtmag, format=fmt
endif else qtyc2={btmag:-99.,vtmag:-99.}

; UCAC4 
qucac4=Exofast_Queryvizier('UCAC4',star,dist/60.,/silent,/all,cfa=cfa)
if long(tag_exist(qucac4,'bmag',/quiet)) ne 0L then begin
   printf, lun,'# UCAC4, Zacharias+, 2012'
   printf, lun,'# http://adsabs.harvard.edu/abs/2012yCat.1322....0Z'
   printf, lun,'# Matching is done by nearest neighbor with ~10% failure rate'
   if n_elements(qucac4) gt 1 then begin
      printandlog,'Warning: More than 1 UCAC-4 source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 UCAC-4 source found; using nearest one only.'
      junk = min(qucac4._r,m)
      qucac4=qucac4[m]
   endif
   if keyword_set(apass) then comment1 = '' else comment1 = '#           ' 
   if keyword_set(apass) then comment2 = '' else comment2 = '#       ' 

   printf, lun, '# APASS DR6 (via UCAC4), Henden+ 2016'
   printf, lun, '# http://adsabs.harvard.edu/abs/2016yCat.2336....0H'
   if qucac4.bmag ne qtyc2.btmag and qucac4.bmag gt -9 and qucac4.e_bmag ne 99 then printf, lun,comment1+'B',qucac4.bmag,max([0.02d,qucac4.e_bmag*0.01d]),qucac4.e_bmag*0.01d, format=fmt
   if qucac4.vmag ne qtyc2.vtmag and qucac4.vmag gt -9 and qucac4.e_vmag ne 99 then printf, lun,comment1+'V',qucac4.vmag,max([0.02d,qucac4.e_vmag*0.01d]),qucac4.e_vmag*0.01d, format=fmt
   if qucac4.gmag gt -9 and qucac4.e_gmag ne 99 then printf, lun,comment2+'gSDSS',qucac4.gmag,max([0.02d,qucac4.e_gmag*0.01d]),qucac4.e_gmag*0.01d, format=fmt
   if qucac4.rmag gt -9 and qucac4.e_rmag ne 99 then printf, lun,comment2+'rSDSS',qucac4.rmag,max([0.02d,qucac4.e_rmag*0.01d]),qucac4.e_rmag*0.01d, format=fmt
   if qucac4.imag gt -9 and qucac4.e_imag ne 99 then printf, lun,comment2+'iSDSS',qucac4.imag,max([0.02d,qucac4.e_imag*0.01d]),qucac4.e_imag*0.01d, format=fmt

;   if qucac4.Jmag gt -9  or qucac4.Hmag gt -9 or qucac4.Kmag gt -9 then begin
;      printf, lun, '# 2MASS (via UCAC4), Cutri+ 2003'
;      printf, lun, '# http://adsabs.harvard.edu/abs/2003yCat.2246....0C'   
;   endif
;   if qucac4.Jmag gt -9 then printf, lun,'J2M',qucac4.Jmag,max([0.02d,qucac4.e_Jmag]),qucac4.e_Jmag, format=fmt
;   if qucac4.Hmag gt -9 then printf, lun,'H2M',qucac4.Hmag,max([0.02d,qucac4.e_Hmag]),qucac4.e_Hmag, format=fmt
;   if qucac4.Kmag gt -9 then printf, lun,'K2M',qucac4.Kmag,max([0.02d,qucac4.e_Kmag]),qucac4.e_Kmag, format=fmt
endif; else qucac4={Jmag:-99.,Hmag:-99.,Kmag:-99.}


; Paunzen, 2015 Stromgren
qpaunzen15=Exofast_Queryvizier('J/A+A/580/A23/catalog',star,dist/60.,/silent,/all,cfa=cfa)
if long(tag_exist(qpaunzen15,'vmag',/quiet)) ne 0L then begin
   if n_elements(qpaunzen15) gt 1 then begin
      printandlog,'Warning: More than 1 Paunzen source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 Paunzen source found; using nearest one only.'
      junk = min(qpaunzen15._r,m)
      qpaunzen15=qpaunzen15[m]
   endif
   ubvymags=strom_conv(qpaunzen15.vmag,max([0.01d,qpaunzen15.e_vmag]),$
                       qpaunzen15.b_y,max([0.02d,qpaunzen15.e_b_y]),$
                       qpaunzen15.m1,max([0.02d,qpaunzen15.e_m1]),$
                       qpaunzen15.c1,max([0.02d,qpaunzen15.e_c1]),/silent)
   printf, lun, '# Stromgren photometry, Paunzen, 2015'
   printf, lun, '# http://adsabs.harvard.edu/abs/2015A%26A...580A..23P'
   printf, lun, '# Matching is done by nearest neighbor with ~10% failure rate'
   if keyword_set(stromgren) then comment = '' else comment = '#        '

   if ubvymags(0) gt -9 then printf, lun,comment+'uStr',ubvymags(0),max([0.02d,ubvymags(1)]), ubvymags(1), format=fmt
   if ubvymags(2) gt -9 then printf, lun,comment+'vStr',ubvymags(2),max([0.02d,ubvymags(3)]), ubvymags(3), format=fmt
   if ubvymags(4) gt -9 then printf, lun,comment+'bStr',ubvymags(4),max([0.02d,ubvymags(5)]), ubvymags(5), format=fmt
   if ubvymags(6) gt -9 then printf, lun,comment+'yStr',ubvymags(6),max([0.02d,ubvymags(7)]), ubvymags(7), format=fmt
endif else qpaunzen15={vmag:-99.}

; get Mermilliod 1991 UBV ;; by default skip (Gaia better)
qmermilliod91=Exofast_Queryvizier('II/168/ubvmeans',star,dist/60.,/silent,/all,cfa=cfa) 
if long(tag_exist(qmermilliod91,'vmag',/quiet)) ne 0L then begin
   if n_elements(qmermilliod91) gt 1 then begin
      printandlog,'Warning: More than 1 Mermilliod source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 Mermilliod source found; using nearest one only.'
      junk = min(qmermilliod91._r,m)
      qmermilliod91=qmermilliod91[m]
   endif

   if keyword_set(merm) then comment='' else comment='#           '
   printf, lun, '# Mermilliod, 1994'
   printf, lun, '# http://adsabs.harvard.edu/abs/1994yCat.2193....0M'
   printf, lun, '# Matching is done by nearest neighbor with ~10% failure rate'

   if qmermilliod91.u_b+qmermilliod91.b_v+qmermilliod91.vmag gt -9 and $
      finite(qmermilliod91.e_u_b) and finite(qmermilliod91.e_b_v) and $
      finite(qmermilliod91.e_vmag) then begin
      printf, lun, comment+'U',qmermilliod91.u_b+qmermilliod91.b_v+qmermilliod91.vmag,$
              max([0.02d,sqrt(qmermilliod91.e_u_b^2+qmermilliod91.e_b_v^2+qmermilliod91.e_vmag^2)]),$
              sqrt(qmermilliod91.e_u_b^2+qmermilliod91.e_b_v^2+qmermilliod91.e_vmag^2), format=fmt
   endif
   
   if qmermilliod91.b_v+qmermilliod91.vmag gt -9 and $
      finite(qmermilliod91.e_b_v) and $
      finite(qmermilliod91.e_vmag) then begin
      printf, lun, comment+'B',qmermilliod91.b_v+qmermilliod91.vmag,$
              max([0.02d,sqrt(qmermilliod91.e_b_v^2+qmermilliod91.e_vmag^2)]),$
              sqrt(qmermilliod91.e_b_v^2+qmermilliod91.e_vmag^2), format=fmt
   endif
   if qmermilliod91.vmag gt -9 and finite(qmermilliod91.e_vmag) then begin
      printf, lun, comment+'V',qmermilliod91.vmag,$
              max([0.02d,qmermilliod91.e_vmag]), qmermilliod91.e_vmag, format=fmt
   endif
endif else qmermilliod91={vmag:-99.}

; KIS DR2
qkis=Exofast_Queryvizier('J/AJ/144/24/kisdr2',star,dist/60.,/silent,cfa=cfa,/all)
if long(tag_exist(qkis,'KIS',/quiet)) ne 0L then begin
   printf, lun, '# KIS DR2, Greiss+ 2012'
   printf, lun, '# http://adsabs.harvard.edu/abs/2012AJ....144...24G'
   printf, lun, '# Matching is done by nearest neighbor with ~10% failure rate'
   if n_elements(qkis) gt 1 then begin
      printandlog,'Warning: More than 1 KIS source found; using nearest one only.',logname
      printf, lun,'# Warning: More than 1 KIS source found; using nearest one only.'

      sep = angsep(qtic.raj2000*!dpi/180d0,qtic.dej2000*!dpi/180d0,qkis.raj2000*!dpi/180d0, qkis.dej2000*!dpi/180d0)*180d0/!dpi*3600d0 ;; arcsec
      junk = min(sep,match)
      ;match = crossref(star[0], star[1], qkis.raj2000, qkis.dej2000)
      qkis = qkis[match]
   endif
   
   if keyword_set(kepler) then comment = '' else comment = '#        '
   
   if qkis.umag gt -9 and finite(qkis.e_umag) then printf, lun,comment+'UKIS',qkis.umag,max([0.02d,qkis.e_umag]),qkis.e_umag, format=fmt
   if qkis.gmag gt -9 and finite(qkis.e_gmag) then printf, lun,comment+'gKIS',qkis.gmag,max([0.02d,qkis.e_gmag]),qkis.e_gmag, format=fmt
   if qkis.rmag gt -9 and finite(qkis.e_rmag) then printf, lun,comment+'rKIS',qkis.rmag,max([0.02d,qkis.e_rmag]),qkis.e_rmag, format=fmt
   if qkis.imag gt -9 and finite(qkis.e_imag) then printf, lun,comment+'iKIS',qkis.imag,max([0.02d,qkis.e_imag]),qkis.e_imag, format=fmt
endif else qkis={umag:-99.,gmag:-99.,rmag:-99.,imag:-99.}

if ~finite(qtic.mass) or ~finite(qtic.rad) or ~finite(qtic.teff) or ~finite(target.parallax) then begin
   ;; values not in TICv8.2. compute based on mamajek's table
   g_rp = target.g-target.rp
   bp_rp = target.bp-target.rp
   h_k = target.h2m-target.k2m
   j_h = target.j2m-target.h2m
   ks_w1 = target.k2m-target.w1  
   w1_w2 = target.w1-target.w2
   w1_w3 = target.w1-target.w3
   w1_w4 = target.w1-target.w4
   
   star = 0
   if finite(g_rp) then star = getstar('G_RP',g_rp,minmass=0.1d0) $
   else if finite(bp_rp) then star = getstar('BP_RP',bp_rp,minmass=0.1d0) $
   else if finite(h_k) then star = getstar('H_K',h_k,minmass=0.1d0) $
   else if finite(j_h) then star = getstar('J_H',j_h,minmass=0.1d0) $
   else if finite(ks_w1) then star = getstar('KS_W1',ks_w1,minmass=0.1d0) $
   else if finite(w1_w2) then star = getstar('W1_W2',w1_w2,minmass=0.1d0) $
   else if finite(w1_w3) then star = getstar('W1_W3',w1_w3,minmass=0.1d0) $
   else if finite(w1_w4) then star = getstar('W1_W4',w1_w4,minmass=0.1d0)
   
   if (size(star))[2] eq 8 then begin
      printf, priorlun, '#### Estimating stellar properties from colors via Pecaut & Mamajek (2013) #####'
      
      if ~finite(qtic.mass) or ~finite(qtic.rad) or ~finite(qtic.teff) then begin
         printf, priorlun, star.msun, format='("mstar",x,f0.2)'
         printf, priorlun, star.r_rsun, format='("rstar",x,f0.3)'
         printf, priorlun, star.teff, format='("teff",x,i5)'
      endif

      ;; compute photometric parallax based on distance modulus
      if ~finite(target.parallax) then begin
         magdiff = target.k2m - star.m_ks
         if ~finite(magdiff) then magdiff = target.j2m-star.m_j
         if ~finite(magdiff) then magdiff = target.G-star.m_g
         if finite(magdiff) then begin
            distance = 10^((magdiff+5d0)/5d0)
            parallax = 1d3/distance         
            printf, priorlun, parallax,format='("parallax",x,f0.3)'
            printf, priorlun, distance,format='("distance",x,f0.3)'
         endif
      endif
      printf, priorlun, '#################################################################'
   endif

endif




free_lun, priorlun
free_lun, lun

printandlog, 'Successfully retrieved SED and prior information. See ' + priorfile + ' and ' + sedfile,logname

end
