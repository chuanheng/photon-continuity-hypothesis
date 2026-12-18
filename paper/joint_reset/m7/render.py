"""Build both review PDFs with Pandoc 3.1.11.1 and typst 0.15.2."""
from pathlib import Path
import subprocess
import typst

STYLE=r'''
#set page(width:182mm, height:245mm, margin:(top:21mm,bottom:19mm,left:19mm,right:19mm),
header:context [
#set text(font:"Inter",size:8pt,weight:"semibold",fill:rgb("176965"))
PHOTON IDENTITY  #h(5pt) / #h(5pt) RESEARCH NOTE   #h(1fr)   18 DEC 2026   #h(5pt) ·  #h(5pt) M7
#v(-3pt)
#line(length:100%,stroke:0.6pt+rgb("7caaa7"))
],
footer:context [
#set text(font:"Inter",size:8pt,fill:rgb("506273"))
REVIEW DRAFT    ·    PUBLISHED SUMMARIES AND MODELS  #h(1fr) #counter(page).display("1 / 1",both:true)
])
#set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:SIZEpt,lang:"LANG",fill:rgb("162633"))
#set par(leading:LEADem,justify:true)
#set block(spacing:0.93em)
#set table(stroke:(x,y)=>(bottom:0.45pt+rgb("a1bbb8")),fill:(x,y)=>if y==0 {rgb("e0efec")})
#show heading: set text(font:("Inter","Noto Sans CJK SC"),fill:rgb("135e61"))
#show heading.where(level:1): set text(size:23pt,hyphenate:false,fill:rgb("112d48"))
#show heading.where(level:2): set text(size:14pt)
#show link: set text(fill:rgb("116669"))
#show math.equation.where(block:true): set text(size:11pt)
#show enum: set text(size:10.0pt)
'''

def render(lang):
    stem='paper_'+lang
    pages=Path(stem+'.md').read_text().split('<!-- page -->')
    style=STYLE.replace('LANG',lang).replace('SIZE','11.6' if lang=='en' else "12.0").replace('LEAD','0.74' if lang=='en' else '0.95')
    result=[]
    for i,md in enumerate(pages):
        body=subprocess.check_output(['pandoc','-f','markdown','-t','typst','--wrap=none'],input=md,text=True)
        body=body.replace('planck.reduce','ℏ').replace('times.circle','⊗').replace('angle.r','"⟩"').replace('angle.l','"⟨"')
        result.append(body)
    src=style+'\n#pagebreak()\n'.join(result)
    pdf,warnings=typst.compile_with_warnings(src.encode(),timestamp=1797552000)
    print(lang, [str(w) for w in warnings][:4])
    Path(stem+'.pdf').write_bytes(pdf)

if __name__=='__main__':
    for lang in ['en','zh']:
        render(lang)
