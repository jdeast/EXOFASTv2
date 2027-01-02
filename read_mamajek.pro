function read_mamajek,minmass=minmass

  line = ''
  filename = filepath('EEM_dwarf_UBVIJHK_colors_Teff.txt',$
                      root_dir=getenv('EXOFAST_PATH'))
  
  openr, lun, filename, /get_lun
  for i=0L, 21 do readf, lun, line
  readf, lun, line
  hdr = strsplit(line,/extract)
  hdr[0] = strmid(hdr[0],1)
  msunndx = where(hdr eq 'Msun')
  hdr = hdr[1:n_elements(hdr)-2] ;; remove SpT
  
  for i=0L, n_elements(hdr)-1 do hdr[i] = repstr(hdr[i],'-','_')

  nrows = 118
  dentries = dblarr(30,nrows) + !values.d_nan
  spt = strarr(nrows) + ''

  for i=0L, nrows-1 do begin
     readf, lun, line
     if strpos(line,'#SpT') eq 0 then break ;; end of data, stop    
     if (strpos(line,'#'))[0] eq 0 then continue ;; comment, ignore

     entries = strsplit(line,' :',/extract) ;; there are colons for some reason?

     ;; if minmass is set, ignore values lower
     if n_elements(minmass) eq 1 then begin
        if entries[msunndx] eq '...' then continue
        if double(entries[msunndx]) lt minmass then continue
     endif

     spt[i] = entries[0]

     ;; trim the SpT (string) off
     entries = entries[1:n_elements(entries)-2]

     ;; populate the 2D array of doubles
     good = where(strpos(entries,'...') eq -1)
     dentries[good,i] = double(entries[good])
  endfor
  free_lun, lun

  ;; clean rows that are all NaN
  good = where(spt ne '')

  ;; create the structure
  mamajek = create_struct('SpT',spt[good])
  for i=n_elements(hdr)-1,0,-1 do begin
     mamajek = create_struct(hdr[i],transpose(dentries[i,good]),mamajek)
  endfor
  
  return, mamajek
  
end
  
