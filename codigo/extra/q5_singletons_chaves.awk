# Como q5_singletons.awk (Emenda 8), mas imprime a chave de cada alelo com exatamente um
# portador em vez de contar. Entrada: "CHROM:POS:REF:ALT<TAB>AMOSTRA,AMOSTRA,...," ordenada por
# posição. Guarda só os alelos da posição corrente (memória constante).
function fecha(   a) { for (a in c) if (c[a] == 1) print a; delete c; delete v }
BEGIN { FS = "\t" }
{
  split($1, f, ":"); pos = f[1] ":" f[2]
  if (pos != ult) { fecha(); ult = pos }
  n = split($2, s, ",")
  for (i = 1; i <= n; i++) if (s[i] != "") { k = $1 SUBSEP s[i]; if (!(k in v)) { v[k] = 1; c[$1]++ } }
}
END { fecha() }
