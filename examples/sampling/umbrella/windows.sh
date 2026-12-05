#!/bin/sh
# Create one directory per umbrella window, with the restraint of the window.
for d in 2.2 2.4 2.6 2.8 3.0 3.2 3.4 3.6 3.8 4.0 4.2 4.4 4.6 4.8 5.0; do
    mkdir -p "$d"
    cp complex.xyz "$d/"
    sed "s/XXX/$d/" window.key > "$d/complex.key"
done
