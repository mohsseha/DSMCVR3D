#!/bin/sh
# Compiles src/ (and test/) into build/. Needs only a JDK (written with OpenJDK 23).
set -e
cd "$(dirname "$0")"
rm -rf build.new
mkdir -p build.new
javac -Xlint:-options --add-modules jdk.incubator.vector -d build.new $(find src test -name '*.java') 2>&1 | grep -v "using incubating module" || true
test -f build.new/fastvr/RunCase.class
rm -rf build
mv build.new build
