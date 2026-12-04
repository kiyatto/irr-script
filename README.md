# irr-script

A partially-working script for IRR!

Usage: `Rscript irr.R file1.csv file2.csv`
*You may have to install the following R libraries: dplyr, tidyr, readr, tibble, stringr

This script is quite picky with the files it accepts. 
The questions and responses should line up as well as possible--the script does some preprocessing in removing blank lines and such, but if there is extra unrelated text outside of the grid, it will error out. Both files should have the same number of respondents and same number of questions in the exact same order for matching and comparison to work.
All brackets must also match up, or the cell will be skipped (as of now).
