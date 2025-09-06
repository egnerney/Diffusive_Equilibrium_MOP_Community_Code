#! /bin/bash
#
cp hyper_2f1.hpp /$HOME/include
#
g++ -c -g -Wall -I /$HOME/include hyper_2f1.cpp
if [ $? -ne 0 ]; then
  echo "Compile error."
  exit
fi
#
mv hyper_2f1.o ~/libcpp/hyper_2f1.o
#
echo "Normal end of execution."
