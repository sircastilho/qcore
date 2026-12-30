#set document(title:"Q-CoRe | Technical status and research plan",author:("Daniel Castilho de Oliveira Neto","Filipe Camargo Dalmatti Alves Lima"),date:none)
#set page(paper:"a4",margin:(x:21mm,y:22mm),header:[#text(font:"Liberation Sans",size:9pt,fill:rgb("#007961"))[Q-CoRe    /    KonoLab] #h(1fr) #text(size:9pt)[PROJECT REPORT]
#line(length:100%,stroke:0.6pt+rgb("#007961"))],footer:[#line(length:100%,stroke:0.4pt+rgb("#9caeb6"))
#text(size:9pt)[Daniel Castilho de Oliveira Neto · Filipe Camargo Dalmatti Alves Lima] #h(1fr) #context counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:11pt,fill:rgb("#16374a"))
#set par(justify:true,leading:.52em)
#show heading: set text(font:"Liberation Sans",size:18pt)
#show heading.where(level:2): set text(size:12pt,fill:rgb("#007961"))
#for p in read("../PROJECT_REPORT.md").trim().split("\n\n") {
 if p.starts-with("### ") {heading(level:2,p.slice(4))}
 else if p.starts-with("## ") {
  if not p.starts-with("## 1.") {pagebreak()}
  heading(level:1,p.slice(3))
 } else if p.starts-with("# ") {heading(level:1,p.slice(2))}
 else {par(p)}
}
