;; SEDDEBLEND is an NSTARSxNBANDS boolean specifying which stars each magnitude applies to
function deblend_sed, seds, bands, redo=redo, logname=logname

sz = size(seds)
if sz[0] ne 2 then printandlog, 'ERROR: sed must have at least 2 stars',logname
nstars = sz[1]
nbands = n_elements(bands)

modelflux = dblarr(nbands,nstars)

;; store the filter transmission curves in memory to avoid expensive disk IO at each step
common deblend_block, filter_transmissions
if n_elements(filter_transmissions) eq 0 or keyword_set(redo) then begin
   filter_transmissions = ptrarr(nbands,/allocate_heap)
   for i=0L, nbands-1 do begin
      filter = readfilter(bands[i],logname)
      if (size(filter))[2] ne 8 then begin
         printandlog, 'ERROR: ' + bands[i] + ' not recognized, cannot deblend.',logname
         stop
      endif
      *(filter_transmissions[i]) = filter
   endfor
endif

for i=0L, nbands-1 do begin
   for j=0L, nstars-1 do begin

      ;; weighted mean of flux
      filter = *(filter_transmissions[i])
      modelflux[i,j] = total(seds[j,*]*filter.transmission)/filter.filter_sum 

   endfor
endfor

return, modelflux

end
