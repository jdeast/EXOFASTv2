;; compiles exofastv2 as an IDL save file for a virtual machine
;; (license free use)
pro mkexofastv2

path = getenv('EXOFAST_PATH') + path_sep()

;; create auxialliary functions
resolve_all, resolve_procedure='mksed',/cont,/quiet
save, /routines, filename=path + 'mksed.sav'

resolve_all, resolve_procedure='mkticsed',resolve_function=['wget'],/cont,/quiet
save, /routines, filename=path + 'mkticsed.sav'

resolve_all, resolve_procedure='mkprior',/cont,/quiet
save, 'getpriorline','mkprior','strsplit','tag_exist',/routines, filename=path + 'mkprior.sav'

;; create the main EXOFASTv2 executeable
resolve_all, resolve_procedure=['exofastv2','ramp_func'],$ ;; the main routine; ramp_func is called by name through curvefit (#23)
             resolve_function=['exofast_chi2v2','exofast_random','mkss','reverse'],$ ;; these are run with call_function and do not get resolved automatically
             /cont,/quiet
save, /routines, filename=path + 'exofastv2.sav'

;; create the HTML help pages
mk_html_help, path, path + 'exofastv2.html'

end
