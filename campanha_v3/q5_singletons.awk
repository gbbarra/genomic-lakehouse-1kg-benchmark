# Q5 (Emenda 8): alelos com exatamente um portador, reunindo os portadores de registros
# repetidos do mesmo alelo. Entrada: "CHROM:POS:REF:ALT<TAB>AMOSTRA,AMOSTRA,...," ordenada por
# posição. Guarda só os alelos da posição corrente (memória constante).
function fecha(   a) { for (a in c) if (c[a] == 1) u++; delete c; delete v }
BEGIN { FS = "\t" }
{
  split($1, f, ":"); pos = f[1] ":" f[2]
  if (pos != ult) { fecha(); ult = pos }
  n = split($2, s, ",")
  for (i = 1; i <= n; i++) if (s[i] != "") { k = $1 SUBSEP s[i]; if (!(k in v)) { v[k] = 1; c[$1]++ } }
}
END { fecha(); print u + 0 }
