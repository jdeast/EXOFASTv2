@echo off

REM Set HOME directory (e.g., C:\Users\user\Documents
if not "%USERNAME%"=="%USERNAME: =%" (
  echo "A space in the user name will not parse correctly"
  echo "Using C:\ as home directory to avoid problems"
  setx HOME %SYSTEMDRIVE%\
) else (
  setx HOME %SYSTEMDRIVE%\Users\%USERNAME%\Documents\
)

setx EXOFAST_PATH %HOME%\idl\EXOFASTv2
setx IDL_PATH "<IDL_DEFAULT>:+$HOME/idl"

:: This is hardcoded to 64 bit IDL v8.8. Change to your actual path and uncomment before executing
if not exist %PROGRAMFILES%\Harris\IDL88\bin\bin.x86_64\ (
  echo "ERROR: IDL is not installed in the expected place"
  echo %PROGRAMFILES%\Harris\IDL88\bin\bin.x86_64
  echo "If you've already installed IDL, update your PATH to its location."
)
setx PATH %PROGRAMFILES%\Harris\IDL88\bin\bin.x86_64\

REM make the idl folder
cd %HOME%
mkdir idl
cd idl

REM Make sure EXOFASTv2 is installed
if exist EXOFASTv2\ (
  echo "EXOFASTv2 already installed, checking for updates"
  cd EXOFASTv2
  git pull origin master
  cd ../
) else (
  git clone https://github.com/jdeast/EXOFASTv2.git
)

REM Make sure IDL astronomy library is installed
if exist IDLAstro\ (
  echo "IDLAstro already installed, checking for updates"
  cd IDLAstro
  git pull origin master
  cd ../
) else (
  git clone https://github.com/wlandsman/IDLAstro.git
)

REM Make sure coyote is installed
if exist coyote\ (
  echo "coyote already installed, checking for updates"
  cd coyote
  git pull origin master
  cd ../
) else (
  git clone https://github.com/idl-coyote/coyote.git
)

REM run Hat-3 example to test
%EXOFAST_PATH%\examples\hat3_nolicense\fithat3.bat
