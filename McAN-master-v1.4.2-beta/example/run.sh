#!/bin/bash

../build/McAN siteMask \
--mutation data/mut \
--meta data/meta \
--out out/test.sitemask \
--minfreq 0.01

../build/McAN \
--mutation data/mut \
--meta data/meta \
--sitemask out/test.sitemask \
--out out/test \
--oJSON \
--oGraphML \
--nthread 3
