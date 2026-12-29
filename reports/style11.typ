#set document(author: ("Daniel Castilho de Oliveira Neto", "Filipe Camargo Dalmatti Alves Lima"))
#let ink=rgb("#142e45")
#let teal=rgb("#00776f")
#let sand=rgb("#ebf5f4")
#let sans="Liberation Sans"
#let tag(body)=text(font:sans,size:9pt,weight:"bold",fill:teal,body)
#set page(paper:"a4", margin:(x:21mm,top:23mm,bottom:22mm),header:[#tag[Q-CoRe   /   KonoLab] #h(1fr) #text(font:sans,size:9pt)[SOFTWARE & METHODS   ·   TECHNICAL VALIDATION]
#line(length:100%,stroke:0.6pt+teal)], footer:[#line(length:100%,stroke:0.45pt+rgb("#a6bcbd"))
#text(font:sans,size:8pt)[First author · Daniel Castilho de Oliveira Neto    /    Advisor · Filipe Camargo Dalmatti Alves Lima] #h(1fr) #context counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:11.45pt,fill:ink,lang:"en")
#set par(leading:.57em,justify:true)
#set block(spacing:9pt)
#show heading: set text(font:sans,fill:ink)
#show heading.where(level:1): set text(size:21pt)
#show heading.where(level:2): set text(size:13pt,fill:teal)
#show math.equation.where(block:true): set text(size:11pt)
#let start(n,title)={pagebreak();tag(n);v(4pt);heading(level:1,title)}
#let note(body)=block(fill:sand,inset:11pt,width:100%,radius:2pt)[#set text(font:sans,size:10pt);#set par(justify:false);#body]
#let cap(body)=block[#set text(font:sans,size:9.3pt);#set par(justify:false,leading:.44em);#body]
#let tab(cols,..args)={set text(font:sans,size:9.7pt);set par(justify:false);table(columns:cols,stroke:none,inset:6pt,fill:(x,y)=>if y==0 {ink} else if calc.odd(y){sand},..args)}
#let hd(s)=text(white,weight:"bold",s)
