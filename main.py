import argparse

from ph import (buffer_ph, degree_of_dissociation, strong_acid_ph, strong_base_ph,
                weak_acid_ph, weak_base_ph)


def main():
    p = argparse.ArgumentParser(description="pH calculator (25 °C)")
    sub = p.add_subparsers(dest="kind", required=True)
    for name in ("strong-acid", "strong-base"):
        s = sub.add_parser(name)
        s.add_argument("c", type=float, help="concentration (mol/L)")
    for name in ("weak-acid", "weak-base"):
        s = sub.add_parser(name)
        s.add_argument("c", type=float, help="concentration (mol/L)")
        s.add_argument("--k", type=float, required=True, help="Ka or Kb")
    s = sub.add_parser("buffer")
    s.add_argument("pka", type=float)
    s.add_argument("acid", type=float, help="[HA] (mol/L)")
    s.add_argument("base", type=float, help="[A-] (mol/L)")
    a = p.parse_args()

    if a.kind == "strong-acid":
        ph = strong_acid_ph(a.c)
    elif a.kind == "strong-base":
        ph = strong_base_ph(a.c)
    elif a.kind == "weak-acid":
        ph = weak_acid_ph(a.c, a.k)
        print(f"Dissociation: {100 * degree_of_dissociation(a.c, a.k):.2f} %")
    elif a.kind == "weak-base":
        ph = weak_base_ph(a.c, a.k)
    else:
        ph = buffer_ph(a.pka, a.acid, a.base)

    print(f"pH  = {ph:.2f}")
    print(f"pOH = {14 - ph:.2f}")


if __name__ == "__main__":
    main()
