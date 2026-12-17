"""Vector plot of the identified set. Run next to audit.py."""
from pathlib import Path
from audit import bounds,boundary,witness

x=lambda e:98+690*e/.08
y=lambda d:390-(d-.0042)*300000
grid=[k/10000 for k in range(801)]
pairs=[bounds(e) for e in grid]
lines=['<svg xmlns="http://www.w3.org/2000/svg" width="850" height="475" viewBox="0 0 850 475" role="img" aria-label="在给定日志态下，误配率与相容对比的范围">',
       '<rect width="850" height="475" fill="#fbfcfc"/>',
       '<g font-family="sans-serif" font-size="15" fill="#18314a">']
def text(x0,y0,s,anchor='middle',size=15):
    lines.append(f'<text x="{x0}" y="{y0}" text-anchor="{anchor}" font-size="{size}">{s}</text>')
def line(x0,y0,x1,y1,color,dash='none'):
    lines.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y1}" stroke="{color}" stroke-dasharray="{dash}"/>')
text(30,34,'同样的误配率允许哪些读出结果？','start',21)
text(790,34,'双模理论计算  /  M5','end',14)
for k in range(7):
    d=.0042+k*.0002
    line(98,y(d),788,y(d),'#d4dfe6')
    text(85,y(d)+5,f'{d:.4f}','end')
for k in range(9):
    text(x(k/100),414,str(k)+'%')
text(443,452,'每个历史、方向和日志设置下的误配率')
xy=[f'{x(e):.3f},{y(p[i]):.3f}' for i in (0,1) for e,p in
    (list(zip(grid,pairs)) if i==0 else list(zip(grid,pairs))[::-1])]
lines.append('<polygon fill="#cce9e6" stroke="#137d78" stroke-width="2" points="'+' '.join(xy)+'"/>')
line(98,y(.005),788,y(.005),'#b14c20','6 4')
text(105,y(.005)-10,'限值 0.005','start')
line(x(boundary()),y(.005),x(boundary()),86,'#b14c20')
text(x(boundary()),77,'首次相交 2.3875%')
text(634,257,'所有相容模型的范围')
for name,label,dy in [('independent','I   0.004854',24),('dependent','II  0.005023',-11)]:
    v=y(witness(name)['D'])
    lines.append(f'<circle cx="{x(.05)}" cy="{v}" r="5" fill="#112b47"/>')
    text(x(.05)+11,v+dy,label,'start')
lines.append('</g></svg>')
Path('interval.svg').write_text('\n'.join(lines)+'\n')
