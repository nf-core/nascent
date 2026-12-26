#!/bin/bash
set -eu
echo '865fd8405cd51ee7a5d0bf88eac81123c9fed396f259641df39fbc997d682b86  groHMM.tar.gz' | sha256sum -c -
tar -xzf groHMM.tar.gz --strip-components=1 --wildcards '*/src/*'
patch -d src -p2 --fuzz=0 < gamma.patch
for arm in stock cached; do
    mkdir "$arm"
    cp src/hmm*.c src/MLEfit.c src/*.h "$arm/"
    (
        cd "$arm"
        if [ "$arm" = cached ]; then export PKG_CPPFLAGS="${PKG_CPPFLAGS:-} -DCACHE_GAMMA"; fi
        R CMD SHLIB -o "../$arm.so" *.c
    )
    Rscript fixture.R "$arm" > "$arm.log"
done
cmp stock.log cached.log
cmp stock.rds cached.rds
grep '^TRACE ' stock.log
