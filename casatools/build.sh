#!/bin/bash
echo `which pip`
echo `pip --version`
echo `python --version`
autoconf
CC=/usr/bin/cc CXX=/usr/bin/c++ ./configure --enable-system-grpc
#export  CCACHE_DEBUG=true
export CCACHE_COMPILERCHECK=content
python setup.py install
#python setup.py bdist_wheel
