#!/bin/bash
{
    echo "instance,form,HH,Greedy,g_inisol"

    paste -d',' \
        <(grep '^[0-9]' out1.txt | cut -d',' -f1) \
        <(grep '^[0-9]' out1.txt | cut -d',' -f2) \
        <(grep '^[0-9]' out2.txt | cut -d',' -f2) \
        <(grep '^[0-9]' out3.txt | cut -d',' -f2) \
        <(grep '^[0-9]' out4.txt | cut -d',' -f2)

} > merged1.csv