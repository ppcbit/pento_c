# The distribution of the product of beta-distributed random variables

https://www.dm.fct.unl.pt/sites/www.dm.fct.unl.pt/files/preprints/2012/7_12.pdf

Example command

echo | gcc -xc -E -v -

docker run --rm -t -v $PWD/src:/usr/pento_c/src pento_c /bin/bash -c "gcc -v -Og -c -shared -I/usr/pento_c/include/ /cargs/src/cargs.c -o /usr/pento_c/lib/libcargs.so && gcc -v -pg -Og -I/usr/pento_c/include/ -L/usr/pento_c/lib/ -lflint -lcargs /usr/pento_c/src/main.c -o /usr/pento_c/src/main"

./main -a "12.3,13.4,15.6,12.3,13.4,12.3" -b "2.3,3.4,5.6,2.3,3.4,2.3" -g "0.1,0.1,0.1,0.1,0.1" -x "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2.,2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8,2.9,3.,3.1,3.2,3.3,3.4,3.5,3.6,3.7,3.8,3.9,4.,4.1,4.2,4.3,4.4,4.5,4.6,4.7,4.8,4.9,5.,5.1,5.2,5.3,5.4,5.5,5.6,5.7,5.8,5.9,6.,6.1,6.2,6.3,6.4,6.5,6.6,6.7,6.8,6.9,7.,7.1,7.2,7.3,7.4,7.5,7.6,7.7,7.8,7.9,8.,8.1,8.2,8.3,8.4,8.5,8.6,8.7,8.8,8.9,9.,9.1,9.2,9.3,9.4,9.5,9.6,9.7,9.8,9.9,10."

gcc -v -pg -Og -I/usr/pento_c/include/ -I/workspaces/pento-c/build/include -L/usr/pento_c/lib/ -L/workspaces/pento-c/build/lib -lflint -lpento_c -lcmocka /workspaces/pento-c/src/tests/test.c -o /workspaces/pento-c/test_pento_c

env LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/workspaces/pento-c/build/lib/" ./test_pento_c
