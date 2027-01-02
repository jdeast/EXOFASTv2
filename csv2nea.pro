pro csv2nea, csvfile, neafile=neafile, system_name=system_name

  if n_elements(neafile) eq 0 then neafile = repstr(csvfile,'.csv','.nea.csv')

  readcol, csvfile, parnames, value, uperr, loerr, format='a,a,a,a',comment='#',delimiter=',',/silent

  npars = n_elements(parnames)
  parbase = strarr(npars)
  parndx = lonarr(npars)
  for i=0L, npars-1 do begin
     pieces = strsplit(parnames[i],'_',/extract)
     parbase[i] = strjoin(pieces[0:n_elements(pieces)-2],'_')
     if n_elements(pieces) gt 1 then begin
        parndx[i] = long(pieces[n_elements(pieces)-1])
     endif else parndx[i] = 0
  endfor

  match = where(parbase eq 'mstar', nstars)
  match = where(parbase eq 'Period', nplanets)
  match = where(parbase eq 'gamma', ntelescopes)
  match = where(parbase eq 'u1', nbands)

  ;; read in the mapping from EXOFASTv2 names to NASA Exoplanet Archive names
  mapfilename = filepath('nea_map.txt',root_dir=getenv('EXOFAST_PATH'))
  readcol, mapfilename, exofast_name, nea_name, conversion, format='a,a,d', comment='#',/silent

  spawn, 'git -C $EXOFAST_PATH rev-parse HEAD', output, stderr
  if stderr[0] eq '' then exofast_version = output[0] $
  else exofast_version = ''

  openw, lun, neafile, /get_lun
  printf, lun, '######### PREAMBLE #########'
  printf, lun, '# NASA Exoplanet Archive template for reporting planet parameters for confirmed or validated planets detected by transit and/or radial velocity'
  printf, lun, '# Template Version 1.0 2025-08-12'
  printf, lun, '# This template was prepared by: EXOFASTv2 ' + exofast_version
  printf, lun, ''
  printf, lun, '# NOTES:'
  printf, lun, ''
  printf, lun, '# FILE PREPARATION:'
  printf, lun, '# Format: csv'
  printf, lun, '# # indicates a comment'
  printf, lun, '# * indicates a required row; other rows can be removed or commented out as necessary'
  printf, lun, '# Each file represents one gravitationally-bound system (which can include multiple stars and planets)'
  printf, lun, '# Each section has example rows (commented out) for guidance; they can be removed or left commented out'
  printf, lun, "# All parameters under a 'st_name' or 'pl_name' row are considered to belong to the named object, until a different name is reached (or the end of the file)."
  printf, lun, '# Users are expected to take note of the units anticipated by this template'
  printf, lun, '# If the system has more than one star, copy and paste the stellar parameters section multiple times,'
  printf, lun, '# just be sure to set the host_star_flag to 1 for the star/s that host the planets (two stars can have host_star_flag = 1 for circumbinary planets)'
  printf, lun, ''
  printf, lun, '# NAMING CONVENTIONS'
  printf, lun, '# Names for planets provided in this template must adhere to the accepted catalogs in the NASA Exoplanet Archive (see link below)'
  printf, lun, '# Accepted Catalogs: https://exoplanetarchive.ipac.caltech.edu/applications/Inventory/search.html'
  printf, lun, '# Planets requiring new catalog names to be defined (i.e. the first confirmed planet from a new survey) cannot be submitted using this template'
  printf, lun, ''
  printf, lun, '# PARAMETER DEFINITIONS'
  printf, lun, '# Uncertainties are assumed to be 1-sigma uncertainties'
  printf, lun, '# No specific planet parameter is required but at least one planet parameter must be specified'
  printf, lun, '# Planet parameters must be published in an accepted and refereed journal to be submitted with this template'
  printf, lun, '# Values, uncertainties, and precisions provided in this file MUST match the values, uncertainties, and precisions published in the accepted paper'
  printf, lun, '# Stellar and planet parameters delivered in this file MUST appear in the accepted paper; do not include additional parameters here which are not in the paper'
  printf, lun, ''
  printf, lun, '# GET HELP'
  printf, lun, '# Please submit a helpdesk ticket for assistance with this template: https://exoplanetarchive.ipac.caltech.edu/cgi-bin/Helpdesk/nph-genTicketForm'
  printf, lun, ''

  if n_elements(system_name) eq 0 then system_name = 'STAR'
  stars = ['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X','Y','Z']
  planets = ['b','c','d','e','f','g','h','i','j','k','l','m','n','o','p','q','r','s','t','u','v','w','x','y','z']

  printf, lun, '######### PLANET PARAMETERS #########'

  for j=0L, nplanets-1 do begin
     printf, lun, 'pl_defaultname,',system_name + ' ' + planets[j]

     ;; loop through every parameter in the csv file
     for i=0L, npars-1 do begin
        
        ;; only this object's parameters
        if parndx[i] ne j then continue
        match = (where(exofast_name eq parbase[i]))[0]

        ;; no match, skip it
        if match[0] eq -1 then continue

        ;; not a planet parameter, skip it
        if strpos(nea_name[match],'pl_') eq -1 then continue

        if conversion[match] eq 1d0 then begin
           val = value[i]
           err1 = uperr[i]
           err2 = '-'+loerr[i]
        endif else if conversion[match] eq 0 then begin
           ;; these are more complex conversions
           if parbase[i] eq 'lstar' then begin
              val = strtrim(alog10(value[i]),2)              
              err1 = strtrim(alog10(double(value[i])+double(uperr[i]))-alog10(value[i]),2)
              err2 = '-'+strtrim(alog10(value[i]) - alog10(double(value[i])-double(loerr[i])),2)
              
              ;; err1 = strtrim(abs(uperr[i]/(value[i]*alog(10d0))),2)
              ;; err2 = '-' + strtrim(abs(loerr[i]/(value[i]*alog(10d0))),2)
           endif else begin
              ;; no conversion coded for this parameter; skip it rather
              ;; than print the previous parameter's values
              print, 'CSV2NEA: no conversion for ' + parbase[i] + '; skipping it'
              continue
           endelse
        endif else begin
           val = strtrim(value[i]*conversion[match],2)
           err1 = strtrim(uperr[i]*conversion[match],2)
           err2 = '-'+strtrim(loerr[i]*conversion[match],2)
        endelse
        
        printf, lun, nea_name[match], val, format='(a,",",a)'
        printf, lun, nea_name[match]+'err1', err1, format='(a,",",a)'
        printf, lun, nea_name[match]+'err2', err2, format='(a,",",a)'        
        
     endfor
  endfor

  printf, lun, '######### STELLAR PARAMETERS #########'
  for j=0L, nstars-1 do begin
     
     if nstars gt 1 then st_name = system_name + stars[j] $
     else st_name = system_name
     
     if j eq 0 then host_star = '1' $
     else host_star = '0'
     
     printf, lun, 'st_name,'+ st_name
     printf, lun, 'tic_id,'
     printf, lun, 'host_star,'+ host_star
     
     for i=0L, npars-1 do begin
        
        ;; only this object's parameters
        if parndx[i] ne j then continue
        match = (where(exofast_name eq parbase[i]))[0]
        ;; no match, skip it
        if match[0] eq -1 then continue
        
        ;; not a star parameter, skip it
        if strpos(nea_name[match],'st_') eq -1 then continue
        
        if conversion[match] eq 1d0 then begin
           val = value[i]
           err1 = uperr[i]
           err2 = '-'+loerr[i]
        endif else if conversion[match] eq 0 then begin
           ;; these are more complex conversions
           if parbase[i] eq 'lstar' then begin
              val = strtrim(alog10(value[i]),2)              
              err1 = strtrim(alog10(double(value[i])+double(uperr[i]))-alog10(value[i]),2)
              err2 = '-'+strtrim(alog10(value[i]) - alog10(double(value[i])-double(loerr[i])),2)
              ;; err1 = strtrim(abs(uperr[i]/(value[i]*alog(10d0))),2)
              ;; err2 = '-' + strtrim(abs(loerr[i]/(value[i]*alog(10d0))),2)
           endif else begin
              ;; no conversion coded for this parameter; skip it rather
              ;; than print the previous parameter's values
              print, 'CSV2NEA: no conversion for ' + parbase[i] + '; skipping it'
              continue
           endelse
        endif else begin
           val = strtrim(value[i]*conversion[match],2)
           err1 = strtrim(uperr[i]*conversion[match],2)
           err2 = '-'+strtrim(loerr[i]*conversion[match],2)
        endelse
        
        printf, lun, nea_name[match], val, format='(a,",",a)'
        printf, lun, nea_name[match]+'err1', err1, format='(a,",",a)'
        printf, lun, nea_name[match]+'err2', err2, format='(a,",",a)'        
        
     endfor
     
  endfor
  free_lun, lun
  
end
