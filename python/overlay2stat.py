import os
import re
import sys

# import openpyxl
import pandas as pd

# book = openpyxl.Workbook()
# book.remove(book.active)

statdir = "outdir/wbg"
beddir = "overlay"

# with pd.ExcelWriter('output.xlsx') as writer:
#      df1.to_excel(writer, sheet_name='Sheet1')
#      df2.to_excel(writer, sheet_name='Sheet2')

writer = pd.ExcelWriter("output.xlsx")
# writer.close()

for fn in os.listdir(statdir):
    # table = []
    #
    # if fn.startswith("Sp") is False:
    # continue
    m = re.match("(.*)_peaks.tsv", fn)
    if m is None:
        continue

    name = m.group(1)
    df = pd.read_csv(os.path.join(statdir, fn), sep="\t")
    pos = {}
    for i in range(df.shape[0]):
        values = df.iloc[i, :].values
        chrom = values[0]
        if chrom not in pos:
            pos[chrom] = []
        pos[chrom].append((i, int(values[1]), int(values[2])))
        pass
    bed = os.path.join(beddir, f"{name}.bed")
    indices = []
    annotations = []
    with open(bed) as fi:
        for line in fi:
            if line.startswith("#"):
                continue
            items = line.strip().split("\t")
            if len(items) < 3 or items[1].isdigit() is False:
                continue
            chrom = items[0]
            start = int(items[1])
            end = int(items[2])
            if len(items) > 3:
                annotation = items[3]
            else:
                annotation = ""
            if chrom in pos:
                for idx, s, e in pos[chrom]:
                    if s < end and start <= e:
                        indices.append(idx)
                        annotations.append(annotation)
                        break
                    pass
                pass
            pass
        pass
    sub = pd.DataFrame(df.iloc[indices, :])
    an = pd.DataFrame(
        annotations,
        index=sub.index,
        columns=[
            "annotation",
        ],
    )
    sub = pd.concat(
        [
            sub,
            an,
        ],
        axis=1,
    )

    # print(sub)
    sub = sub.sort_values(
        by=[
            "fold_enrichment",
        ],
        ascending=False,
    )

    def highlight_row_by_gene(row):
        an = row["annotation"].split(":")
        # print("ANGPTL3" in an or "PCSK9" in an)
        # print(row.shape)
        # print(len(row))
        # print(row.size)
        if "ANGPTL3" in an or "PCSK9" in an:
            return [
                "background-color: #FFE0E0; font-weight: bold; color: #C00000;"
            ] * row.size
        else:
            return ["color: #A8A8A8;"] * row.size

        # an.find(";PCSK9")

    format_dict = {
        "fold_enrichment": "{:.1f}",
        "-log10(p_nb)": "{:.2f}",
        "-log10(p_z)": "{:.2f}",
        "-log10(q_nb)": "{:.2f}",
        "-log10(q_z)": "{:.2f}",
    }

    # print("apply color")
    sub = sub.reset_index(drop=True).drop(
        columns=["p_nb", "p_z", "q_nb", "q_z", "name"]
    )
    styled = sub.style.format(format_dict).apply(highlight_row_by_gene, axis=1)
    styled.to_excel(writer, name, index=False)  # , engine="openpyxl")
    # writer.to_excel()
    # print(sub)

writer.close()
