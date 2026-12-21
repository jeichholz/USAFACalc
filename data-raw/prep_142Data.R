#This script prepares the T53 climb data for inclusion in USAFACalc.

testflight1_INS=readr::read_csv("data-raw/testflight1_INS.csv")
testflight1_GPS=readr::read_csv("data-raw/testflight1_GPS.csv")
testflight2_INS=readr::read_csv("data-raw/testflight2_INS.csv")
testflight2_GPS=readr::read_csv("data-raw/testflight2_GPS.csv")


AAPL=readr::read_csv("data-raw/AAPL.csv")
HD=readr::read_csv("data-raw/HD.csv")
JPM=readr::read_csv("data-raw/JPM.csv")

#Save as .rda in the proper directory. Add depends information to the project.
usethis::use_data(testflight1_INS,overwrite=TRUE)
usethis::use_data(testflight1_GPS,overwrite=TRUE)
usethis::use_data(testflight2_INS,overwrite=TRUE)
usethis::use_data(testflight2_GPS,overwrite=TRUE)

usethis::use_data(AAPL,overwrite=TRUE)
usethis::use_data(HD,overwrite=TRUE)
usethis::use_data(JPM,overwrite=TRUE)

#Add documentation file that I'll fill out later.
usethis::use_r("testflight1_INS_doc")
usethis::use_r("testflight1_GPS_doc")
usethis::use_r("testflight2_INS_doc")
usethis::use_r("testflight2_GPS_doc")

usethis::use_r("AAPL_doc")
usethis::use_r("HD_doc")
usethis::use_r("JPM_doc")
