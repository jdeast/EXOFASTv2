#!/bin/bash

# this script will use git to install exofastv2 and its dependences, and test it on
# linux or mac with a zsh, tcsh, or bash shell
# this assumes git is installed and in your path
# NOTE: this will pollute your profile file (e.g., ~/.bashrc) if run multiple times


# make user's idl directory (if it doesn't already exist)
mkdir -p $HOME/idl
cd $HOME/idl

# install dependencies if they don't already exist
if command -v git &> /dev/null; then
    if [ ! -d EXOFASTv2 ]; then git clone https://github.com/jdeast/EXOFASTv2.git;   fi
    if [ ! -d IDLAstro ];  then git clone https://github.com/wlandsman/IDLAstro.git; fi
    if [ ! -d coyote ];    then git clone https://github.com/idl-coyote/coyote.git;  fi
else
    echo "git not found. Install git (or add it to $PATH) and rerun this code."
    exit 0
fi

# determine which shell we're using
#MYSHELL=`echo $0` 
if [ $SHELL == '/bin/bash' ]; then
    PROFILE_FILE=${HOME}/.bashrc
elif [ $SHELL == '/bin/zsh' ]; then
    PROFILE_FILE=${HOME}/.zshrc
elif [ $SHELL == '/bin/tcsh' ]; then
    PROFILE_FILE=${HOME}/.tcshrc
else
    echo "shell not recognized:" $SHELL
fi

# set environment variables
echo '' >> $PROFILE_FILE
echo '# added by $EXOFAST_PATH/setup.sh on' `date +%Y-%m-%dT%H:%M:%S` >> $PROFILE_FILE
if [ $SHELL == '/bin/bash' ] || [ $SHELL == '/bin/zsh' ]; then
    echo 'export EXOFAST_PATH="${HOME}/idl/EXOFASTv2/"' >> $PROFILE_FILE
    if [ -z "$IDL_PATH" ]; then
 	echo 'export IDL_PATH="<IDL_DEFAULT>:+${HOME}/idl}"' >> $PROFILE_FILE
    else
 	# otherwise, append EXOFAST_PATH to your IDL_PATH
 	echo 'export IDL_PATH="${IDL_PATH}:+${HOME}/idl"' >> $PROFILE_FILE
    fi
elif [ $SHELL == '/bin/tcsh' ]; then
    setenv EXOFAST_PATH "${HOME}/idl/EXOFASTv2/"
    if (! $?IDL_PATH) then
 	echo 'setenv IDL_PATH "<IDL_DEFAULT>:+{HOME}/idl"' >> $PROFILE_FILE
    else
 	# otherwise, append EXOFAST_PATH to your IDL_PATH
 	echo 'setenv IDL_PATH "${IDL_PATH}:+${HOME}/idl"' >> $PROFILE_FILE
    fi
fi

# source the PROFILE_FILE to add environment variables to this script
source $PROFILE_FILE
if [ $SHELL == '/bin/zsh' ]; then

  if [ -d "/Applications/Utilities/XQuartz.app" ] || [ -d "/opt/X11" ]; then
    echo "XQuartz is installed."
  else
    echo "XQuartz is required to run IDL; installing"
    # macs need XQuartz to run IDL, which no longer come with the OS
    curl --output $EXOFAST_PATH/install/XQuartz-2.8.5.pkg "https://github.com/XQuartz/XQuartz/releases/download/XQuartz-2.8.5/XQuartz-2.8.5.pkg"
    $EXOFAST_PATH/install/XQuartz-2.8.5.pkg
  fi
fi    

## Install IDL
if which idl >/dev/null 2>&1; then
  echo "IDL is installed."
else
  echo "IDL is not installed; installing. Accept all defaults"
  if [ $SHELL == '/bin/zsh' ]; then
    # mac
    curl --output $EXOFAST_PATH/install/idl91-mac-x86_64.pkg "https://lweb.cfa.harvard.edu/~jeastman/IDLv9.1.0/idl91-mac-x86_64.pkg"
    $EXOFAST_PATH/install/idl91-mac-x86_64.pkg
    echo 'export PATH="$PATH:/Applications/NV5/idl91/bin"' >> $PROFILE_FILE
  else
    # linux
    curl --output $EXOFAST_PATH/install/idl91-linux.tar.gz https://lweb.cfa.harvard.edu/~jeastman/IDLv9.1.0/idl91-linux.tar.gz
    cd $EXOFAST_PATH/install
    tar -xvzf $EXOFAST_PATH/install/idl91-linux.tar.gz
    cd idl91-linux
    ./install.sh
    ## This path is probably wrong!!!
    echo 'export PATH="$PATH:/usr/local/exelis/idl91/bin"' >> $PROFILE_FILE
  fi
  source $PROFILE_FILE
fi 

# run HAT-3 test fit
if which idl >/dev/null 2>&1; then
  echo "Running hat3_nolicense example to test installation"
  idl -arg $EXOFAST_PATH/examples/hat3_nolicense/hat3.args -vm=$EXOFAST_PATH/exofastv2.sav
  if [ $SHELL == '/bin/zsh' ]; then
    pstopdf $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.transits.ps
    open $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.transit.pdf &
    pstopdf $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.sed.eps
    open $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.sed.pdf &
  else
    evince $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.transits.ps &
    evince $HOME/modeling/hat3_nolicense/fitresults/HAT-P-3b.start.sed.eps &
  fi
  echo "If two figures displayed, your EXOFASTv2 installation is working properly."
  echo "If you've purchased an IDL license, you may need to activate it"
else
  echo "IDL installation failed"
fi

