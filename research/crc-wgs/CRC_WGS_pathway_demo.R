# 모의 데이터 | 행은 환자, 열은 유전자
m <- data.frame(
  APC = c(1, 1, 1, 0, 0, 0, 0, 0),
  CTNNB1 = c(1, 0, 0, 1, 0, 0, 0, 0),
  AXIN2 = c(0, 0, 0, 0, 1, 0, 0, 0)
)
rownames(m) <- sprintf("S%02d", seq_len(nrow(m)))
stopifnot(!anyNA(m), all(as.matrix(m) %in% c(0, 1)))
hit <- rowSums(m) > 0
print(m)
print(c(marks = sum(as.matrix(m)), patients = sum(hit), percent = 100 * mean(hit)))
stopifnot(sum(hit) == 5)
