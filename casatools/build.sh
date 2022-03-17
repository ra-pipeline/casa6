#!/bin/bash
echo `which pip`
echo `pip --version`
echo `python --version`
pip install $RECIPE_DIR/dist/casatools-6.4.4.26-cp38-cp38-macosx_10_9_x86_64.whl
