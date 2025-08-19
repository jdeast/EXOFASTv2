;+
; NAME:
;   GETSTAR
;
; PURPOSE:
;   Returns a structure with all values of the star in Mamajek's table
;   interpolated at the VALUE of TAGNAME. Assumes star is a dwarf.
;
; DESCRIPTION:
;
; CALLING SEQUENCE:
;    star = getstar(tagname, value, minmass=0.1)
;
; INPUTS:
;    TAGNAME - The name of the quantity given as a value. This is case
;              insensitve, but must match one of the structure names
;              from read_mamajek.pro (except SpT).
;
;    VALUE   - The value of that tagname for the star of interest.
;
;    MINMASS - The minimum mass of star to be considered. This
;              function will not extrapolate, but will use the minimum
;              value in the table that is above this mass if the star
;              is below this. minmass=0.1 is recommended if generating
;              starting values for MIST evolutionary models.
;
; MODIFICATION HISTORY
; 
;  2024/08 -- Public release -- Jason Eastman (CfA)
;-
function getstar, tagname, value, minmass=minmass

  mamajek = read_mamajek(minmass=minmass)
  tagnames = tag_names(mamajek)

  ;; special case for spectral type (can't interpolate)
  if strupcase(tagname) eq 'SPT' then begin
     match = (where(mamajek.spt eq value))[0]
     if match[0] eq -1 then begin
        message, 'SpT value (' + strtrim(value,2) + ') not found and cannot be interpolated'
     endif else begin
        for i=0L, n_elements(tagnames)-1 do begin
           if i eq 0 then star = create_struct(tagnames[i],mamajek.(i)[match]) $
           else star = create_struct(tagnames[i],mamajek.(i)[match],star)
        endfor
        return, star
     endelse
  endif

  ;; find the tagname that matches
  match = (where(tagnames eq strupcase(tagname)))[0]
  if match eq -1 then begin
     message, tagname + ' not supported, use one of ' + strjoin(tagnames,',')
  endif

  ;; interpolate all columns of the table
  x = interpol(dindgen(n_elements(mamajek.teff)),mamajek.(match),value,/nan)
  for i=0L, n_elements(tagnames)-1 do begin
     if i eq 0 then star = create_struct(tagnames[i],interpolate(mamajek.(i),x)) $
     else star = create_struct(tagnames[i],interpolate(mamajek.(i),x),star)
  endfor

  return, star

end
  
