"""What do the drillers' report files contain? Names of columns and counts only.

Run on the Geological Survey's bulk files, downloaded by hand and never committed:
  python src/drillers_file_check.py FILE.zip [FILE.zip ...] [--out data/drillers_reports]
Reports, for each table: its name, separator, column names, number of rows and how many
rows fill each column. For the wells table it also counts, by decade of completion,
the constructed or reconstructed irrigation wells whose needed columns are all filled.
No depth, yield, level, location, date or name is ever printed or written. The first
line is shown only if it is a line of column names; otherwise the table is refused.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, json, re, zipfile
from collections import Counter
from pathlib import Path

NAME=re.compile(r"[A-Za-z%][A-Za-z0-9_ %()/.#-]{0,60}$")
KEYS={"WELL_ID","INPUT_SEQ_NUMBER","LITHOLOGY_CODE","INTERVAL_ID"}
NEEDED=("STATIC_DEPTH","WELL_DEPTH","EST_YIELD","COMPLE_DATE")
TEST_WORDS=("PUMP","TEST","DRAW","HOURS","GPM","YIELD","BEDROCK","AQUIFER","CASING","SCREEN","DIAM")
csv.field_size_limit(10**9)

def tidy(x): return x.strip().strip('"').strip().upper().replace(" ","_")

def header(line):
    """Separator and column names, or None if the line could hold data."""
    for sep in ("|",",","\t",";"):
        cells=next(csv.reader([line],delimiter=sep))
        names=[tidy(c) for c in cells]
        if len(cells)>1 and KEYS&set(names) and all(NAME.match(c.strip()) for c in cells if c.strip()):
            return sep,names
    return None

def decade(text):
    years=[int(y) for y in re.findall(r"(?<!\d)(19\d\d|20\d\d)(?!\d)",text)]
    if len(years)==1: return f"{years[0]//10*10}s"
    # Two-digit years, as in 04-MAR-1987 written 04-MAR-87.
    short=re.fullmatch(r"\s*\d{1,2}[-/][A-Za-z0-9]{1,3}[-/](\d\d)\s*",text)
    if short:
        y=int(short.group(1)); return f"{(1900 if y>=60 else 2000)+y//10*10}s"
    return "unreadable"

def table(stream,name):
    text=io.TextIOWrapper(stream,encoding="utf-8",errors="replace",newline="")
    found=header(text.readline().lstrip("\ufeff").rstrip("\r\n"))
    if not found: return dict(table=name,refused="first line is not a line of known column names")
    sep,names=found; filled=Counter(); rows=uneven=0; ready=Counter(); irrigation=Counter()
    col={n:i for i,n in enumerate(names)}
    wells=all(k in col for k in NEEDED+("WELL_USE","STATUS"))
    for row in csv.reader(text,delimiter=sep):
        if not row: continue
        rows+=1
        if len(row)!=len(names): uneven+=1; continue
        has=[bool(c.strip()) for c in row]
        for n,h in zip(names,has): filled[n]+=h
        if wells:
            use=row[col["WELL_USE"]].strip().upper(); state=row[col["STATUS"]].strip().upper()
            if (use=="2" or use.startswith("IRRIG")) and not (state=="3" or state.startswith("PLUG")):
                d=decade(row[col["COMPLE_DATE"]]); irrigation[d]+=1
                ready[d]+=all(has[col[k]] for k in NEEDED)
    out=dict(table=name,separator={"\t":"tab"}.get(sep,sep),columns=names,rows=rows,rows_of_wrong_length=uneven,
             filled={n:filled[n] for n in names},
             columns_of_interest=[n for n in names if any(w in n for w in TEST_WORDS)])
    if wells: out.update(irrigation_wells=dict(sorted(irrigation.items())),
                         irrigation_wells_with_level_depth_yield_and_date=dict(sorted(ready.items())))
    return out

def check(path):
    path=Path(path); digest=hashlib.sha256(path.read_bytes()).hexdigest()
    with zipfile.ZipFile(path) as z:
        tables=[]
        for i in z.infolist():
            if i.is_dir(): continue
            with z.open(i) as f: tables.append(table(f,Path(i.filename).name))
    return dict(file=path.name,sha256=digest,tables=tables)

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("files",nargs="+")
    p.add_argument("--out",default=str(Path(__file__).resolve().parents[1]/"data/drillers_reports"))
    a=p.parse_args(); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    result=json.dumps([check(f) for f in a.files],indent=1)
    (out/"file_layout.json").write_text(result+"\n"); print(result)

if __name__=="__main__": main()
