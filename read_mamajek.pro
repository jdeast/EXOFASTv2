function read_mamajek

  line = ''
  filename = filepath('EEM_dwarf_UBVIJHK_colors_Teff.txt',$
                      root_dir=getenv('EXOFAST_PATH'))
  
  openr, lun, filename, /get_lun
  for i=0L, 21 do readf, lun, line
  readf, lun, line
  hdr = strsplit(line,/extract)
  hdr[0] = strmid(hdr[0],1)
  
  nstars = 118
  sptype = strarr(nstars)
  teff = dblarr(nstars) + !values.d_nan
  logt = dblarr(nstars) + !values.d_nan
  bcv = dblarr(nstars) + !values.d_nan
  logl = dblarr(nstars) + !values.d_nan
  mbol = dblarr(nstars) + !values.d_nan
  rstar = dblarr(nstars) + !values.d_nan
  mv = dblarr(nstars) + !values.d_nan
  bmv = dblarr(nstars) + !values.d_nan
  btmvt = dblarr(nstars) + !values.d_nan
  gmv = dblarr(nstars) + !values.d_nan
  bpmrp = dblarr(nstars) + !values.d_nan
  gmrp = dblarr(nstars) + !values.d_nan
  mg = dblarr(nstars) + !values.d_nan
  bmy = dblarr(nstars) + !values.d_nan
  umb = dblarr(nstars) + !values.d_nan
  vmrc = dblarr(nstars) + !values.d_nan
  vmic = dblarr(nstars) + !values.d_nan
  vmks = dblarr(nstars) + !values.d_nan
  jmh = dblarr(nstars) + !values.d_nan
  hmk = dblarr(nstars) + !values.d_nan
  mj = dblarr(nstars) + !values.d_nan
  mks = dblarr(nstars) + !values.d_nan
  ksmw1 = dblarr(nstars) + !values.d_nan
  w1mw2 = dblarr(nstars) + !values.d_nan
  w1mw3 = dblarr(nstars) + !values.d_nan
  w1mw4 = dblarr(nstars) + !values.d_nan
  gmr = dblarr(nstars) + !values.d_nan
  imz = dblarr(nstars) + !values.d_nan
  zmy = dblarr(nstars) + !values.d_nan
  mstar = dblarr(nstars) + !values.d_nan

  for i=0L, nstars-1 do begin
     readf, lun, line
     if (strpos(line,'#'))[0] eq 0 then continue
     entries = strsplit(line,/extract)

     if strpos(entries[0],'...') eq -1 then sptype[i] = entries[0]
     if strpos(entries[1],'...') eq -1 then teff[i] = double(entries[1])
     if strpos(entries[2],'...') eq -1 then logt[i] = double(entries[2])
     if strpos(entries[3],'...') eq -1 then bcv[i] = double(entries[3])
     if strpos(entries[4],'...') eq -1 then logl[i] = double(entries[4])
     if strpos(entries[5],'...') eq -1 then mbol[i] = double(entries[5])
     if strpos(entries[6],'...') eq -1 then rstar[i] = double(entries[6])
     if strpos(entries[7],'...') eq -1 then mv[i] = double(entries[7])
     if strpos(entries[8],'...') eq -1 then bmv[i] = double(entries[8])
     if strpos(entries[9],'...') eq -1 then btmvt[i] = double(entries[9])
     if strpos(entries[10],'...') eq -1 then gmv[i] = double(entries[10])
     if strpos(entries[11],'...') eq -1 then bpmrp[i] = double(entries[11])
     if strpos(entries[12],'...') eq -1 then gmrp[i] = double(entries[12])
     if strpos(entries[13],'...') eq -1 then mg[i] = double(entries[13])
     if strpos(entries[14],'...') eq -1 then bmy[i] = double(entries[14])
     if strpos(entries[15],'...') eq -1 then umb[i] = double(entries[15])
     if strpos(entries[16],'...') eq -1 then vmrc[i] = double(entries[16])
     if strpos(entries[17],'...') eq -1 then vmic[i] = double(entries[17])
     if strpos(entries[18],'...') eq -1 then vmks[i] = double(entries[18])
     if strpos(entries[19],'...') eq -1 then jmh[i] = double(entries[19])
     if strpos(entries[20],'...') eq -1 then hmk[i] = double(entries[20])
     if strpos(entries[21],'...') eq -1 then mj[i] = double(entries[21])
     if strpos(entries[22],'...') eq -1 then mks[i] = double(entries[22])
     if strpos(entries[23],'...') eq -1 then ksmw1[i] = double(entries[23])
     if strpos(entries[24],'...') eq -1 then w1mw2[i] = double(entries[24])
     if strpos(entries[25],'...') eq -1 then w1mw3[i] = double(entries[25])
     if strpos(entries[26],'...') eq -1 then w1mw4[i] = double(entries[26])
     if strpos(entries[27],'...') eq -1 then gmr[i] = double(entries[27])
     if strpos(entries[28],'...') eq -1 then imz[i] = double(entries[28])
     if strpos(entries[29],'...') eq -1 then zmy[i] = double(entries[29])
     if strpos(entries[30],'...') eq -1 then mstar[i] = double(entries[30])

     if strpos(line,'Y4V') eq 0 then break
  endfor
  free_lun, lun

  mamajek = create_struct('sptype',sptype,  'teff',  teff,    'logt',  logt,  $
                          'bcv',   bcv,     'logl',  logl,    'mbol',  mbol,  $
                          'rstar', rstar,   'mv',    mv,      'bmv',   bmv,   $
                          'btmvt', btmvt,   'gmv',   gmv,     'bpmrp', bpmrp, $
                          'gmrp',  gmrp,    'mg',    mg,      'bmy',   bmy,   $
                          'umb',   umb,     'vmrc',  vmrc,    'vmic',  vmic,  $ 
                          'vmks',  vmks,    'jmh',   jmh,     'hmk',   hmk,   $
                          'mj',    mj,      'mks',   mks,     'ksmw1', ksmw1, $
                          'w1mw2', w1mw2,   'w1mw3', w1mw3,   'w1mw4', w1mw4, $
                          'gmr',   gmr,     'imz',   imz,     'zmy',   zmy,   $
                          'mstar', mstar)   
  return, mamajek

end
