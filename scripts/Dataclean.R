
F1 <- read.csv("data/raw/Foa4_gh_data.csv", row.names = NULL)

F1 <- F1[-c(7, 12)]



save(F1, file = "data/fusarium.Rdata")


#For every new script 
load("data/fusarium.Rdata")
