;; Reads a file of input arguments to EXOFASTv2
;; Required for virtual machine (free) use
pro readargs, argfile, priorfile=priorfile, $
              prefix=prefix,$
              rvpath=rvpath, tranpath=tranpath, $
              astrompath=astrompath, dtpath=dtpath, $
              fluxfile=fluxfile,mistsedfile=mistsedfile,$
              sedfile=sedfile,specphotpath=specphotpath,$
              whitedwarf=whitedwarf,$
              fbolsedfloor=fbolsedfloor,teffsedfloor=teffsedfloor, $
              fehsedfloor=fehsedfloor, oned=oned,$
              yy=yy, nomist=nomist, parsec=parsec,v1_1=v1_1, $
              torres=torres, mannrad=mannrad, mannmass=mannmass, $
              mannsynrad=mannsynrad, mannsynmass=mannsynmass, $
              massloss=massloss,massemfloor=massemfloor,$
              teffemfloor=teffemfloor, fehemfloor=fehemfloor, $
              rstaremfloor=rstaremfloor,ageemfloor=ageemfloor,$
              mstaremfloor=mstaremfloor,model_covar=model_covar,$
              fitthermal=fitthermal, fitellip=fitellip, $
              fitreflect=fitreflect, fitphase=fitphase, $
              fitbeam=fitbeam, derivebeam=derivebeam, $
              nstars=nstars,starndx=starndx, $
              seddeblend=seddeblend,fitdilute=fitdilute, $
              nplanets=nplanets, $
              fittran=fittran, fitrv=fitrv, $
              rossiter=rossiter, fitdt=fitdt, $
              circular=circular, tides=tides, $ 
              alloworbitcrossing=alloworbitcrossing, $
              chen=chen, i180=i180, $
              search_period_alias=search_period_alias,$
              fitslope=fitslope, fitquad=fitquad, rvepoch=rvepoch, $
              noclaret=noclaret, $
              ttvs=ttvs, tivs=tivs, tdeltavs=tdeltavs, $
              longcadence=longcadence, exptime=exptime, ninterp=ninterp, $
              rejectflatmodel=rejectflatmodel,$
              noprimary=noprimary, requiresecondary=requiresecondary,$
              fitspline=fitspline, splinespace=splinespace, $
              fitsubspline=fitsubspline, subsplinespace=subsplinespace, $
              fitramp=fitramp, fitwavelet=fitwavelet, $              
              planetndx=planetndx,transit_star_ndx=transit_star_ndx,$
              star_bound=star_bound, link_orbit=link_orbit,$
              planet_is_star=planet_is_star,$
              extrachi2func=extrachi2func,$
              nbody=nbody,$
              fitlogmp=fitlogmp,$
              fitvcve=fitvcve, fitchord=fitchord, fitsign=fitsign, $
              fittt=fittt, earth=earth, $             
              transitrange=transitrange,rvrange=rvrange,$
              sedrange=sedrange,emrange=emrange, $
              debug=debug, verbose=verbose, delay=delay,$
              maxsteps=maxsteps, nthin=nthin, maxmem=maxmem, maxtime=maxtime, $
              maxgr=maxgr, mintz=mintz, $
              dontstop=dontstop, $              
              ntemps=ntemps,tf=tf,keephot=keephot,$
              randomfunc=randomfunc, seed=seed,$
              stretch=stretch,$
              nthreads=nthreads,$
              skiptt=skiptt, $
              usernote=usernote,$
              mksummarypg=mksummarypg,$
              nocovar=nocovar,$
              plotonly=plotonly, bestonly=bestonly, $
              logname=logname

;; first get the log name so we can log any errors
line = ''
openr, lun, argfile, /get_lun
while not eof(lun) do begin
   readf, lun, line
   entries = strsplit(line,'=',/extract)
   if strupcase(strtrim(entries[0],2)) eq 'PREFIX' then begin
      prefix = strtrim(entries[1],2)
      logname = prefix + 'log'
      break
   endif
endwhile
free_lun, lun

openr, lun, argfile, /get_lun
while not eof(lun) do begin
   readf, lun, line
   line = (strsplit(line,'#',/extract,/preserve_null))[0]
   if line ne '' then begin
      entries = strsplit(line,'=',/extract)
      if n_elements(entries) eq 2 then begin

         ;; replace environment variables with their values
         entries[1] = exofast_expand_path(entries[1])

         if strupcase(strtrim(entries[0],2)) eq 'PRIORFILE' then begin
            priorfile = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'RVPATH' then begin
            rvpath = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'TRANPATH' then begin
            tranpath = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'ASTROMPATH' then begin
            astrompath = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'DTPATH' then begin
            dtpath = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FLUXFILE' then begin
            fluxfile = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'MISTSEDFILE' then begin
            mistsedfile = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'SEDFILE' then begin
            sedfile = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'SPECPHOTPATH' then begin
            specphotpath = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FBOLSEDFLOOR' then begin
            fbolsedfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'TEFFSEDFLOOR' then begin
            teffsedfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'FEHSEDFLOOR' then begin
            fehsedfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'ONED' then begin
            oned = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TEFFEMFLOOR' then begin
            teffemfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'FEHEMFLOOR' then begin
            fehemfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'RSTAREMFLOOR' then begin
            rstaremfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'MSTAREMFLOOR' then begin
            mstaremfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'MODEL_COVAR' then begin
            model_covar = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'AGEEMFLOOR' then begin
            ageemfloor = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'PREFIX' then begin
            prefix = strtrim(entries[1],2)
         endif else if strupcase(strtrim(entries[0],2)) eq 'CIRCULAR' then begin
            circular = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITSLOPE' then begin
            fitslope = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITQUAD' then begin
            fitquad = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITTT' then begin
            fittt = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'RVEPOCH' then begin
            rvepoch = double(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'ROSSITER' then begin
            rossiter = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'CHEN' then begin
            chen = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SEDDEBLEND' then begin
            seddeblend = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITDILUTE' then begin
            fitdilute = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITTHERMAL' then begin
            fitthermal = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITREFLECT' then begin 
            fitreflect = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITPHASE' then begin 
            fitphase = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITELLIP' then begin
            fitellip = json_parse(entries[1],/toarray)
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITBEAM' then begin
            fitbeam = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'DERIVEBEAM' then begin
            derivebeam = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NTHIN' then begin
            nthin = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'MAXSTEPS' then begin
            maxsteps = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'MAXTIME' then begin
            maxtime = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'DONTSTOP' then begin
            dontstop = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NTEMPS' then begin
            ntemps = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'TF' then begin
            tf = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'KEEPHOT' then begin
            keephot = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'DEBUG' then begin
            debug = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'VERBOSE' then begin
            verbose = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'DELAY' then begin
            delay = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'SEED' then begin
            seed = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'PLOTONLY' then begin
            plotonly = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'BESTONLY' then begin
            bestonly = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'LONGCADENCE' then begin
            longcadence = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'EXPTIME' then begin
            exptime = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NINTERP' then begin
            ninterp = long(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'REJECTFLATMODEL' then begin
            rejectflatmodel = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NOPRIMARY' then begin
            noprimary = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'REQUIRESECONDARY' then begin
            requiresecondary = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'MAXGR' then begin
            maxgr = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'MINTZ' then begin
            mintz = double(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'YY' then begin
            yy = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TORRES' then begin
            torres = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NOMIST' then begin
            nomist = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'PARSEC' then begin
            parsec = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'V1_1' then begin
            v1_1 = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'MANNRAD' then begin
            mannrad = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'MANNMASS' then begin
            mannmass = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'MANNSYNRAD' then begin
            mannsynrad = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'MANNSYNMASS' then begin
            mannsynmass = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NOCLARET' then begin
            noclaret = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TIDES' then begin
            tides = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NPLANETS' then begin
            nplanets = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'NSTARS' then begin
            nstars = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'STARNDX' then begin
            starndx = long(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITRV' then begin
            fitrv = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITTRAN' then begin
            fittran = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITDT' then begin
            fitdt = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITLOGMP' then begin
            fitlogmp = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TTVS' then begin
            ttvs = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TIVS' then begin
            tivs = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TDELTAVS' then begin
            tdeltavs = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'EARTH' then begin
            earth = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'TRANSITRANGE' then begin
            transitrange = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'RVRANGE' then begin
            rvrange = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SEDRANGE' then begin
            sedrange = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'EMRANGE' then begin
            emrange = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'I180' then begin
            i180 = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SEARCH_PERIOD_ALIAS' then begin
            search_period_alias = boolean(json_parse(entries[1],/toarray))            
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITVCVE' then begin
            fitvcve = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITCHORD' then begin
            fitchord = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITSIGN' then begin
            fitsign = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NOCOVAR' then begin
            nocovar = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'ALLOWORBITCROSSING' then begin
            alloworbitcrossing = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'STRETCH' then begin
            stretch = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'NTHREADS' then begin
            nthreads = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITSPLINE' then begin
            fitspline = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SPLINESPACE' then begin
            splinespace = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITSUBSPLINE' then begin
            fitsubspline = boolean(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SUBSPLINESPACE' then begin
            subsplinespace = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITWAVELET' then begin
            fitwavelet = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'FITRAMP' then begin
            fitramp = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'PLANETNDX' then begin
            planetndx = long(entries[1])
         endif else if strupcase(strtrim(entries[0],2)) eq 'TRANSIT_STAR_NDX' then begin
            transit_star_ndx = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'STAR_BOUND' then begin
            star_bound = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'LINK_ORBIT' then begin
            link_orbit = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'PLANET_IS_STAR' then begin
            planet_is_star = double(json_parse(entries[1],/toarray))
         endif else if strupcase(strtrim(entries[0],2)) eq 'SKIPTT' then begin
            skiptt = boolean(float(entries[1]))
         endif else if strupcase(strtrim(entries[0],2)) eq 'USERNOTE' then begin
            usernote = entries[1]
         endif else if strupcase(strtrim(entries[0],2)) eq 'MKSUMMARYPG' then begin
            mksummarypg = boolean(float(entries[1]))
         endif else begin
            printandlog, entries[0] + ' argument not recognized', logname
         endelse
      endif else printandlog, 'invalid line: ' + line, logname
   endif
endwhile
free_lun, lun

end
