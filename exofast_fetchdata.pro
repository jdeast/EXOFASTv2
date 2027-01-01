;+
; NAME:
;   EXOFAST_FETCHDATA
;
; PURPOSE:
;   Makes sure a model grid that is hosted on Zenodo, not in the git
;   repository, is present under $EXOFAST_PATH. On first use, it
;   downloads the grid's tarball, checks its size, and unpacks it
;   into $EXOFAST_PATH at the paths the code reads.
;
;   Every Zenodo pin (record id, file name, size, md5) lives in the
;   CASE statement below, and only there. To publish a new version of
;   a grid, upload it as a new version of the same Zenodo concept
;   record and update its entry here. Check a download's md5 outside
;   IDL with install/check_zenodo_md5.sh.
;
; CALLING SEQUENCE:
;   ok = exofast_fetchdata(name [, LOGNAME=logname])
;
; INPUTS:
;   NAME - The grid's name. One of:
;          'mist_v1.2'  - MIST v1.2 EEP tracks (mist/MIST_v1.2_tracks/)
;          'whitedwarf' - Tremblay white-dwarf SED grid (sed/whitedwarf/)
;
; OPTIONAL INPUTS:
;   LOGNAME - The log file that messages are written to.
;
; RESULT:
;   1 if the grid is present (or was fetched), 0 if it could not be
;   fetched. Whoever calls it reports the failure.
;
; ENVIRONMENT:
;   EXOFAST_DATA_URL - Optional. A URL (e.g., http://host/dir) that holds
;                      the same tarballs, used instead of Zenodo.
;
; NOTES:
;   The grid counts as present when the LAST file in its tarball
;   exists, so an unpack that was interrupted is redone. Nothing is
;   fetched when an existing checkout already holds the files.
;
;   IDL has no built-in md5. The download is checked by its size, and
;   gzip's own CRC is checked when it is unpacked.
;
;   A COMMON block remembers the grids already checked, so callers in
;   the likelihood cost one string comparison per call.
;
; MODIFICATION HISTORY:
;   2027/01 -- Written: the MIST v1.2 and white-dwarf grids moved to
;              Zenodo.
;-
function exofast_fetchdata, name, logname=logname

  common exofast_fetchdata_block, checked

  if n_elements(checked) ne 0 then begin
     if (where(checked eq name))[0] ne -1 then return, 1
  endif

  case name of
     'mist_v1.2': begin
        record = '25867881'
        file = 'EXOFASTv2_MIST_v1.2_tracks.tar.gz'
        size = 292722423LL
        md5 = '4a1fcc5dfaad449b753669537aa17859'
        sentinel = ['mist','MIST_v1.2_tracks','MIST_v1.2_feh_p0.50_afe_p0.0_vvcrit0.4_EEPS','30000M.track.eep.idl']
     end
     'whitedwarf': begin
        record = '25867873'
        file = 'EXOFASTv2_whitedwarf_Tremblay.tar.gz'
        size = 73329454LL
        md5 = '8cae3b3d2fd314803b31ffbb8f156356'
        sentinel = ['sed','whitedwarf','teff_140000_logg_9.5_y_0.0.idl']
     end
     else: begin
        printandlog, 'EXOFAST_FETCHDATA: unknown grid "' + name + '"', logname
        return, 0
     end
  endcase

  root = getenv('EXOFAST_PATH')
  nsent = n_elements(sentinel)
  sentfile = filepath(sentinel[nsent-1],root_dir=root,subdir=sentinel[0:nsent-2])
  if file_test(sentfile) then begin
     if n_elements(checked) eq 0 then checked = [name] $
     else checked = [checked, name]
     return, 1
  endif

  ;; $EXOFAST_DATA_URL points at a mirror holding the same files (for
  ;; offline clusters, or testing)
  mirror = getenv('EXOFAST_DATA_URL')
  if mirror ne '' then url = mirror + '/' + file $
  else url = 'https://zenodo.org/records/' + record + '/files/' + file + '?download=1'
  tarball = filepath(file,root_dir=root)
  part = tarball + '.part'

  printandlog, 'The ' + name + ' model grid is not in $EXOFAST_PATH. Downloading it (' + $
               strtrim(string(size/1d6,format='(f10.1)'),2) + ' MB, once) from', logname
  printandlog, '  ' + url, logname

  ;; download to a .part file, so an interrupted download is never
  ;; mistaken for a complete one
  catch, error
  if error ne 0 then begin
     catch, /cancel
     if obj_valid(net) then obj_destroy, net
     printandlog, 'ERROR: downloading ' + url + ' failed: ' + !error_state.msg, logname
     if file_test(part) then file_delete, part, /allow_nonexistent
     return, 0
  endif
  net = obj_new('IDLnetURL')
  junk = net->get(url=url, filename=part)
  obj_destroy, net
  catch, /cancel

  got = (file_info(part)).size
  if got ne size then begin
     printandlog, 'ERROR: downloaded ' + strtrim(got,2) + ' bytes of ' + file + $
                  '; expected ' + strtrim(size,2) + '. Try again, or download it by hand from', logname
     printandlog, '  ' + url + ' (md5 ' + md5 + ')', logname
     printandlog, 'and unpack it in $EXOFAST_PATH.', logname
     file_delete, part, /allow_nonexistent
     return, 0
  endif
  file_move, part, tarball, /overwrite

  ;; unpack into $EXOFAST_PATH; the tarball's paths start at the repo root
  printandlog, 'Unpacking ' + file + ' into ' + root, logname
  catch, error
  if error ne 0 then begin
     catch, /cancel
     printandlog, 'ERROR: unpacking ' + tarball + ' failed: ' + !error_state.msg, logname
     return, 0
  endif
  ver = long(strsplit(!version.release,'.',/extract))
  if n_elements(ver) lt 3 then ver = [ver,0L,0L]
  if ver[0]*100L + ver[1]*10L + ver[2] ge 851L then begin
     ;; FILE_UNTAR (IDL 8.5.1+, a library routine) reads .tar.gz
     ;; directly. Called by name (not CALL_PROCEDURE), so mkexofastv2's
     ;; RESOLVE_ALL bundles it into exofastv2.sav for the VM
     file_untar, tarball, root
  endif else begin
     spawn, 'tar -xzf "' + tarball + '" -C "' + root + '"'
  endelse
  catch, /cancel

  if ~file_test(sentfile) then begin
     printandlog, 'ERROR: unpacked ' + tarball + ', but ' + sentfile + ' is missing', logname
     return, 0
  endif
  file_delete, tarball, /allow_nonexistent

  if n_elements(checked) eq 0 then checked = [name] $
  else checked = [checked, name]
  return, 1

end
