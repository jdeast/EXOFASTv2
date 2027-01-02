function readfilter, filtername, logname

  ;; this would break properly named filters. An underscore was a bad choice...
  ;if strpos(filtername,'_') ne 0 then filtername = str_replace(filtername,'_','/')
  
  idlfile = filepath(filtername+'.idl',root_dir=getenv('EXOFAST_PATH'),subdir=['sed','filtercurves'])
  if file_test(idlfile) then begin
     goto, finish
  endif
  
  ;; if we're not using the SVO name, figure out the right name
  readcol, filepath('filternames2.txt', root_dir=getenv('EXOFAST_PATH'),subdir=['sed','mist']), keivannames, mistnames, claretnames, svonames, format='a,a,a,a', comment='#',/silent
  
  match = (where(svonames eq filtername))[0]              
  if match eq -1 then match = (where(keivannames eq filtername))[0]
  if match eq -1 then match = (where(mistnames eq filtername))[0]
  if match eq -1 then match = (where(claretnames eq filtername))[0]


  if match eq -1 then begin
     print, 'No matches and not in $EXOFAST_PATH/sed/mist/filternames2.txt; searching SVO for ' + filtername
     getfilter, str_replace(filtername,'_','/')
     if file_test(idlfile) then goto, finish
  endif
   
  if match eq -1 then begin
     printandlog, 'ERROR: ' + filtername + ' not recognized',logname
     return, 0
  endif

  if svonames[match] eq 'Unsupported' then begin
     printandlog, 'ERROR: ' + filtername + ' was recognized, but there is no entry for SVO.',logname
     printandlog, 'Add the SVO ID (see https://svo2.cab.inta-csic.es/theory/fps)',logname
     printandlog, 'in the last column of $EXOFAST_PATH/sed/mist/filternames2.txt',logname
     return, 0
  endif

  idlfile = filepath(svonames[match]+'.idl',root_dir=getenv('EXOFAST_PATH'),subdir=['sed','filtercurves'])

  ;; filter save file doesn't exist, make it
  if not file_test(idlfile) then getfilter, str_replace(svonames[match],'_','/')

  ;; retrieval failed
  if not file_test(idlfile) then begin
     printandlog, 'ERROR: ' + filtername + ' was recognized, but no filter profile could be retrieved.',logname
     return, 0
  endif

  finish:
  restore, idlfile
  filter_new = create_struct(filter,'filter_sum',total(filter.transmission))
  return, filter_new

end
