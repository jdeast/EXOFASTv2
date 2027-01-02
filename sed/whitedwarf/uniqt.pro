pro uniqt

  files = file_search('*.idl',count=nfiles)

  teffs = dblarr(nfiles)
  for i=0L, nfiles-1 do begin
     teffs[i] = (strsplit(files[i],'_',/extract))[1]
  endfor

  sorted = sort(teffs)
  sortt = teffs[sorted]
  uniqt = sortt[uniq(sortt)]

  print, uniqt

  stop
  
end
