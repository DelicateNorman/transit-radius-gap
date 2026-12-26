#!/bin/sh
set -eu
python3 -B certify.py
python3 -B independent.py
