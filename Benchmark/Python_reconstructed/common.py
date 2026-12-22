import csv, os, re
csv.field_size_limit(10**9)
USI = re.compile(r'^mzspec:([^:]+):(.*):scan:[^:]*$')
def strip_ext(sn):
    for e in (".mzML",".mzXML",".mzml",".mzxml"):
        if sn.endswith(e): return sn[:-len(e)]
    return sn
def file_keys(file_info):
    """dataset + filename-without-extension keys of all microbiomeMASST files"""
    keys=set()
    with open(file_info,newline='',encoding='utf-8',errors='replace') as f:
        for row in csv.DictReader(f):
            keys.add((row.get("MassIVE") or "")+"\x00"+strip_ext(os.path.basename(row.get("Filepath") or "")))
    return keys
