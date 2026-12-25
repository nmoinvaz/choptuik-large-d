#!/bin/sh
# usage: nk_box_49_check.sh RAWCLONE [extra args of nk_box_49_check.py]
# RAWCLONE: a clone of choptuik-large-d-raw with the folders I361-box-second-macm3, I361-box-lower-macm3 and
# I361-box-lower2-macm3.  Run from solver/inner_conv.
R=$1; shift
P=$R/I361-box-second-macm3/centre.json.gz:$R/I361-box-lower-macm3/box_r0:4
P=$P,$R/I361-box-lower-macm3/centre_r1.json.gz:$R/I361-box-lower-macm3/box_r1:7
P=$P,$R/I361-box-lower-macm3/centre_r2b.json.gz:$R/I361-box-lower-macm3/box_r2b:17
P=$P,$R/I361-box-lower-macm3/centre_r3b.json.gz:$R/I361-box-lower-macm3/box_r3b:4
P=$P,$R/I361-box-lower2-macm3/centre_r3.json.gz:$R/I361-box-lower2-macm3/box_r4:16
P=$P,$R/I361-box-lower2-macm3/centre_r4.json.gz:$R/I361-box-lower2-macm3/box_r5:2
P=$P,$R/I361-box-lower2-macm3/centre_r5.json.gz:$R/I361-box-lower2-macm3/box_r6:5
exec python3 nk_box_49_check.py --parts=$P "$@"
