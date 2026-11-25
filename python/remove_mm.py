import sys

with open(sys.argv[1]) as fi:
    for line in fi:
        if line.startswith("#"):
            sys.stdout.write(line)
        else:
            items = line.split("\t")
            # if items[0] != 'RHO_0':continue
            n_mm = 0
            for c in items[3]:
                if c != "A" and c != "G" and c != "T" and c != "C":
                    n_mm += 1
                    if n_mm > 3:
                        break
            # print(n_mm, items[4], items[5], items[3])
            if n_mm <= 3:
                sys.stdout.write(line)
