BEGIN {
    FS = OFS = "\t"
    if (MIN_N == "")   MIN_N = 10      # informative chunks (same as $5 > 10)
    if (MIN_Q == "")   MIN_Q = 10      # phred per INFORMATIVE chunk
}

{ sub(/\r$/, "") }

NR == 1 { print $0, "q_per_informative", "informative_fraction"; next }

{
    n = $5 + 0; w = $6 + 0; dose = $9 + 0
    q    = (n > 0) ? ($7 + 0) / n : 0
    frac = (w > 0) ? n / w : 0

    if (n > MIN_N && q >= MIN_Q)
        print $0, sprintf("%.2f", q), sprintf("%.4f", frac)
}
