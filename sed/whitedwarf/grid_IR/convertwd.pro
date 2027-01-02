;; read WD atmosphere models from here:
;; https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/
;; and format them for EXOFASTv2
pro convertwd

  files = file_search('grid_IR/*IR',count=nfiles)
  for i=0L, nfiles-1 do begin
     openr, lun, files[i], /get_lun


     w1 = dindgen(24000)/1000+0.1d

     firstatm = 1B
     newatm = 0B

     ;; read the wavelengths
     line = ''
     readf, lun, line
     nwaves = double(line)
     wavelength = dblarr(nwaves)
     wavei = 0L
     while wavei lt nwaves do begin
        readf, lun, line
        entries = strsplit(line,/extract)
        nentries = n_elements(entries)
        wavelength[wavei:wavei+nentries-1] = double(entries)
        wavei += nentries
     endwhile

     
     while not eof(lun) do begin

        readf, lun, line
        entries = strsplit(line,/extract)
        teff = double(entries[3])
        gravity = alog10(double(entries[6]))
        y = double(entries[9])        

        atm = dblarr(nwaves)
        atmi = 0L
        while atmi lt nwaves do begin
           readf, lun, line
           entries = strsplit(line,/extract)
           nentries = n_elements(entries)
           atm[atmi:atmi+nentries-1] = double(entries)
           atmi += nentries
        endwhile

        ;; resample to NEXTGEN wavelength grid
        lamflam1 = interpol(atm,wavelength/1d4,w1)
        save, lamflam1, filename=string(teff,gravity,y,format='("teff_",i06,"_logg_",f3.1,"_y_",f3.1,".idl")')
        
     endwhile
           
  endfor

end
