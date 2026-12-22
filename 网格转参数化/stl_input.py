"""Strict local STL reader. Its coordinates have no intrinsic unit."""
from pathlib import Path
from math import isfinite
from struct import unpack_from
import re

MAX_FACES=40000
MAX_BYTES=16*1024*1024
UNITS={'毫米 (mm)':1.0,'厘米 (cm)':10.0,'米 (m)':1000.0,'英寸 (in)':25.4}
number=r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
xyz=r'\s+('+number+r')\s+('+number+r')\s+('+number+r')\s*'
vertex=re.compile(r'(?i)vertex'+xyz)
normal=re.compile(r'(?i)facet\s+normal'+xyz)

def read_stl(path,unit):
    if unit not in UNITS:raise ValueError('请选择明确的 STL 来源单位。')
    f=Path(path)
    if f.suffix.lower()!='.stl' or not f.is_file():raise ValueError('本版仅支持本地 STL 文件。')
    with f.open('rb') as source:b=source.read(MAX_BYTES+1)
    if len(b)>MAX_BYTES:raise ValueError('STL 文件超过 16 MiB。')
    n=unpack_from('<I',b,80)[0] if len(b)>=84 else -1
    if n>=0 and 84+50*n==len(b):
        if not 1<=n<=MAX_FACES:raise ValueError('请选择 1 至 4 万三角面的 STL。')
        p=[]
        for i in range(n):
            v=unpack_from('<9f',b,96+50*i)
            p.extend(tuple(v[j:j+3]) for j in (0,3,6))
    else:
        try:lines=[s.strip() for s in b.decode('utf-8-sig').splitlines() if s.strip()]
        except UnicodeDecodeError:raise ValueError('STL 不完整或编码无法识别。') from None
        if len(lines)<9 or not re.fullmatch(r'(?i)solid(?:\s.*)?',lines[0]) or not re.fullmatch(r'(?i)endsolid(?:\s.*)?',lines[-1]):
            raise ValueError('STL 不完整或不是标准文本 STL。')
        n,rem=divmod(len(lines)-2,7)
        if rem or not 1<=n<=MAX_FACES:raise ValueError('文本 STL 面数或格式不合法。')
        p=[]
        for i in range(1,len(lines)-1,7):
            rows=lines[i:i+7]
            if not normal.fullmatch(rows[0]) or rows[1].lower()!='outer loop' or rows[5].lower()!='endloop' or rows[6].lower()!='endfacet':
                raise ValueError('文本 STL 的三角面格式不合法。')
            for row in rows[2:5]:
                match=vertex.fullmatch(row)
                if not match:raise ValueError('STL 顶点格式不合法。')
                p.append(tuple(float(x) for x in match.groups()))
    # Scale exactly once from file numbers to the fitting core’s millimetres.
    pts=[tuple(x*UNITS[unit] for x in v) for v in p]
    if any(not isfinite(x) or abs(x)>1e6 for v in pts for x in v):raise ValueError('STL 包含无效或超范围坐标。')
    return pts,list(range(len(pts)))

