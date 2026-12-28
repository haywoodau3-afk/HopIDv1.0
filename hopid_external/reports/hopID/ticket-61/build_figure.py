from __future__ import annotations
import json, math, html
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent
PDB = PACKAGE / 'evidence/1hrc.pdb'
REPORT = PACKAGE / 'evidence/e8-results.json'
OUT = PACKAGE / 'figure'
OUT.mkdir(parents=True, exist_ok=True)
W, H = 2300, 1510

# Nature-style TOC palette: restrained teal, ink, and warm amber.
INK = '#183b43'
TEAL = '#278b88'
TEAL_DARK = '#176c70'
TEAL_LIGHT = '#dcefed'
AMBER = '#db8c2e'
AMBER_DARK = '#a85c12'
PAPER = '#fbfcfa'
CARD = '#ffffff'
MUTED = '#657a80'
FAINT = '#dce6e5'
PALE = '#edf3f1'
RED = '#b75c62'

# Parse the deposited C-alpha trace for chain A, retaining first atom per residue.
ca = []
seen = set()
for line in PDB.read_text(errors='replace').splitlines():
    if not line.startswith('ATOM') or line[12:16].strip() != 'CA' or line[21:22].strip() != 'A':
        continue
    alt = line[16:17]
    resid = (int(line[22:26]), line[26:27].strip())
    if resid in seen or alt not in (' ', 'A'):
        continue
    seen.add(resid)
    ca.append({'res': resid[0], 'ins': resid[1], 'name': line[17:20].strip(),
               'xyz': tuple(float(line[s:e]) for s,e in ((30,38),(38,46),(46,54)))})
by_res = {a['res']: a for a in ca}
assert 62 in by_res and 65 in by_res
site_a, site_b = by_res[62], by_res[65]
source = json.loads(REPORT.read_text())
run = source['case_results']['meaningful/aes_gcm/compress=false']
nonce = bytes.fromhex(run['nonce_hex'])
cipher_and_tag = bytes.fromhex(run['ciphertext_and_tag_hex'])
magic = b'HOPID-E8-v1\n'
frame = magic + nonce + cipher_and_tag
assert len(frame) == 53 and len(frame) * 8 == 424
bits = ''.join(f'{byte:08b}' for byte in frame)
assert run['ciphertext_preview_hex'] == '7d679f5c2b949712a140e0f10113364d'

# Fixed orthographic view, applied identically to every structure panel.
az, el = math.radians(48), math.radians(22)
def raw_projection(atom):
    x,y,z = atom['xyz']
    return (x*math.cos(az) + y*math.sin(az),
            -x*math.sin(az)*math.sin(el) + y*math.cos(az)*math.sin(el) + z*math.cos(el))
raw = [raw_projection(a) for a in ca]
rx = [p[0] for p in raw]; ry = [p[1] for p in raw]
minx,maxx,miny,maxy = min(rx),max(rx),min(ry),max(ry)

def esc(s): return html.escape(str(s), quote=True)
def txt(x,y,s,size=17,fill=INK,weight=400,anchor='start',family='Arial, Helvetica, sans-serif',extra=''):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="{family}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}" {extra}>{esc(s)}</text>'
def line(x1,y1,x2,y2,stroke=FAINT,width=2,extra=''):
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{stroke}" stroke-width="{width}" {extra}/>'
def rect(x,y,w,h,fill,stroke='none',sw=0,r=0,extra=''):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>'
def fmt(p): return f'{p[0]:.2f},{p[1]:.2f}'

def map_points(box):
    x,y,w,h=box
    pad=11
    s=min((w-2*pad)/(maxx-minx),(h-2*pad)/(maxy-miny))
    ox=x+(w-s*(maxx-minx))/2-s*minx
    oy=y+(h-s*(maxy-miny))/2+s*maxy
    return [(ox + px*s, oy - py*s) for px,py in raw]

def draw_trace(box, base=TEAL, opacity=1.0, width=6.3, dashed=False, color_by_segment=False):
    p=map_points(box)
    out=[]
    # soft under-stroke gives the thin C-alpha trace depth on the warm white canvas.
    out.append('<g fill="none" stroke-linecap="round" stroke-linejoin="round">')
    for i in range(len(p)-1):
        if ca[i+1]['res'] - ca[i]['res'] > 1:
            continue
        c=base
        if color_by_segment:
            # teal-to-deep-blue progression follows sequence order, still from real CA coordinates.
            t=i/max(1,len(p)-2)
            c = blend('#2a9c91','#256d82',t)
        dash=' stroke-dasharray="7 5"' if dashed else ''
        if not dashed:
            out.append(f'<path d="M {fmt(p[i])} L {fmt(p[i+1])}" stroke="#ffffff" stroke-width="{width+3:.1f}" opacity="{opacity*.78:.2f}"/>')
        out.append(f'<path d="M {fmt(p[i])} L {fmt(p[i+1])}" stroke="{c}" stroke-width="{width:.1f}" opacity="{opacity:.2f}"{dash}/>')
    out.append('</g>')
    return ''.join(out), p

def blend(a,b,t):
    def rgb(s): return tuple(int(s[i:i+2],16) for i in (1,3,5))
    aa,bb=rgb(a),rgb(b)
    v=tuple(round(x*(1-t)+y*t) for x,y in zip(aa,bb))
    return '#%02x%02x%02x'%v

def anchor(cx,cy,label=None,dx=0,dy=0, color=AMBER, radius=9):
    out=[f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius+9}" fill="{color}" opacity=".14"/>',
         f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="{color}" stroke="#ffffff" stroke-width="3"/>',
         f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="none" stroke="{INK}" stroke-width="1.6"/>']
    if label:
        tx,ty=cx+dx,cy+dy
        out.append(line(cx,cy,tx+(9 if dx<0 else -8),ty-5,stroke=color,width=1.5))
        out.append(txt(tx,ty,label,14,INK,700))
    return ''.join(out)

def marker_id(pid='amber'):
    return f' marker-end="url(#arrow-{pid})"'

def panel(x,y,w,h,letter,title,sub):
    return (rect(x,y,w,h,CARD,FAINT,1.5,16) +
            f'<circle cx="{x+35}" cy="{y+36}" r="20" fill="{TEAL_DARK}"/>' +
            txt(x+35,y+43,letter,22,'#ffffff',700,'middle') +
            txt(x+67,y+39,title,23,INK,700) +
            txt(x+27,y+76,sub,15,MUTED,400))

def star(cx,cy,r=9):
    pts=[]
    for i in range(10):
        a=-math.pi/2+i*math.pi/5
        rr=r if i%2==0 else r*.44
        pts.append(f'{cx+rr*math.cos(a):.1f},{cy+rr*math.sin(a):.1f}')
    return f'<polygon points="{" ".join(pts)}" fill="{AMBER_DARK}" stroke="#ffffff" stroke-width="1.5"/>'

def zoom_detail(box, mode='marked'):
    """Magnify the real C-alpha neighbourhood around the two assumed sites."""
    x,y,w,h=box
    local=[atom for atom in ca if 59 <= atom['res'] <= 68]
    coords=[raw_projection(atom) for atom in local]
    lx=[v[0] for v in coords]; ly=[v[1] for v in coords]
    lo_x,hi_x,lo_y,hi_y=min(lx),max(lx),min(ly),max(ly)
    left,top=x+13,y+31; dw,dh=w-26,h-43
    scale=min(dw/(hi_x-lo_x),dh/(hi_y-lo_y))
    ox=left+(dw-scale*(hi_x-lo_x))/2-scale*lo_x
    oy=top+(dh-scale*(hi_y-lo_y))/2+scale*hi_y
    pos={atom['res']:(ox+u*scale,oy-v*scale) for atom,(u,v) in zip(local,coords,strict=True)}
    out=[rect(x,y,w,h,'#ffffff',FAINT,1.2,10,'fill-opacity=".97"'),
         txt(x+11,y+19,'SITE DETAIL · RESIDUES 59–68',10,TEAL_DARK,700,extra='letter-spacing=".55"')]
    for a1,a2 in zip(local,local[1:]):
        if a2['res']-a1['res']!=1: continue
        p1,p2=pos[a1['res']],pos[a2['res']]
        out.append(line(*p1,*p2,stroke='#9aafae',width=3.0,extra='stroke-linecap="round"'))
    p1,p2=pos[62],pos[65]
    if mode=='overlay':
        out.append(line(*p1,*p2,stroke=TEAL_DARK,width=7,extra=marker_id('teal')))
        out.append(line(*p1,*p2,stroke=AMBER,width=3,extra='stroke-dasharray="6 4"'+marker_id()))
    else:
        out.append(line(*p1,*p2,stroke=AMBER,width=3.5,extra=marker_id()))
    for res,pt,color in ((62,p1,TEAL_DARK),(65,p2,AMBER_DARK)):
        out.append(f'<circle cx="{pt[0]:.1f}" cy="{pt[1]:.1f}" r="6.5" fill="{AMBER if mode=="marked" else "#ffffff"}" stroke="{color}" stroke-width="2.2"/>')
    out.append(txt(p1[0]-7,p1[1]-10,'62',10,INK,700,'end'))
    out.append(txt(p2[0]+7,p2[1]+14,'65',10,INK,700))
    if mode=='overlay':
        out.append(rect(x+w-73,y+7,62,19,'#fff3e2','none',0,9))
        out.append(txt(x+w-42,y+21,'5.02 Å',10,AMBER_DARK,700,'middle'))
    return ''.join(out)

parts=[]
parts.append(f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>HopID one-hop encrypted message on a real protein structure</title>
<desc>Seven panels show the PDB 1HRC cytochrome c trace, assumed virtual anchors A:CA:62 and A:CA:65, a one-edge hypothetical Marcus path, exact coordinate overlays, and an AES-256-GCM message reconstructed from 424 ordered one-bit sidecars.</desc>
<defs>
 <marker id="arrow-amber" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="{AMBER}"/></marker>
 <marker id="arrow-teal" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="{TEAL_DARK}"/></marker>
 <filter id="soft" x="-20%" y="-20%" width="140%" height="140%"><feGaussianBlur stdDeviation="4"/></filter>
</defs>
<rect width="{W}" height="{H}" fill="{PAPER}"/>
''')
# Editorial header.
parts.append(txt(72,52,'HOPID  /  VISUAL ABSTRACT',15,TEAL_DARK,700,extra='letter-spacing="2.1"'))
parts.append(txt(72,111,'A one-hop model paired with an encrypted digital message',39,INK,700))
parts.append(txt(72,151,'Real cytochrome c coordinates  ·  hypothetical virtual anchors  ·  external ordered bit sidecars',19,MUTED,400))
parts.append(line(72,178,W-72,178,FAINT,2))

# Four panels across the first row.
top_y, top_h = 205, 520
top_w, gap = 520, 24
xs=[72+i*(top_w+gap) for i in range(4)]
# A. Original protein.
x=xs[0]; parts.append(panel(x,top_y,top_w,top_h,'A','Original protein','Horse-heart cytochrome c · experimental PDB 1HRC'))
trace,p=draw_trace((x+34,top_y+120,top_w-68,top_h-166),base=TEAL_DARK,width=6.6,color_by_segment=True)
parts.append(trace)
he=[44.630,28.127,5.911]
he_atom={'xyz':tuple(he)}
hx,hyraw=raw_projection(he_atom)
# project heme using same global map scale as the trace
b=(x+34,top_y+120,top_w-68,top_h-166); bx,by,bw,bh=b; pd=11
sc=min((bw-2*pd)/(maxx-minx),(bh-2*pd)/(maxy-miny)); ox=bx+(bw-sc*(maxx-minx))/2-sc*minx; oy=by+(bh-sc*(maxy-miny))/2+sc*maxy
hpt=(ox+hx*sc,oy-hyraw*sc)
parts.append(star(*hpt,10)); parts.append(txt(hpt[0]+12,hpt[1]+5,'heme Fe',13,AMBER_DARK,700))
parts.append(txt(x+27,top_y+top_h-24,'Native coordinates shown as a Cα trace',13,MUTED))
# B. Marked protein with assumed virtual sites.
x=xs[1]; parts.append(panel(x,top_y,top_w,top_h,'B','Host paired with sidecars','External records bind to hypothetical anchor responses'))
trace,p=draw_trace((x+34,top_y+120,top_w-68,top_h-166),base=TEAL_DARK,width=6.2,color_by_segment=True)
parts.append(trace)
a=p[ca.index(site_a)]; bpt=p[ca.index(site_b)]
parts.append(line(*a,*bpt,stroke=AMBER,width=2.7,extra='stroke-dasharray="5 5"'))
parts.append(anchor(*a,'A:CA:62',dx=-76,dy=-18,radius=8))
parts.append(anchor(*bpt,'A:CA:65',dx=16,dy=31,radius=8))
parts.append(rect(x+29,top_y+top_h-43,top_w-58,24,TEAL_LIGHT,'none',0,12))
parts.append(txt(x+top_w/2,top_y+top_h-26,'Virtual anchors only · structure bytes unchanged',12,TEAL_DARK,700,'middle'))
# C. One-hop path on unmarked original structure.
x=xs[2]; parts.append(panel(x,top_y,top_w,top_h,'C','Hopchain on original','One modeled transfer · A:CA:62 → A:CA:65 · 5.02 Å'))
trace,p=draw_trace((x+34,top_y+120,top_w-68,top_h-166),base='#aebfbe',opacity=.76,width=5.4)
parts.append(trace)
a=p[ca.index(site_a)]; bpt=p[ca.index(site_b)]
parts.append(line(a[0],a[1],bpt[0],bpt[1],stroke=AMBER,width=4.6,extra=marker_id()))
parts.append(f'<circle cx="{a[0]:.1f}" cy="{a[1]:.1f}" r="6" fill="#fff" stroke="{TEAL_DARK}" stroke-width="3"/>')
parts.append(f'<circle cx="{bpt[0]:.1f}" cy="{bpt[1]:.1f}" r="6" fill="#fff" stroke="{AMBER_DARK}" stroke-width="3"/>')
parts.append(zoom_detail((x+330,top_y+320,170,140),'original'))
parts.append(rect(x+27,top_y+top_h-46,top_w-54,26,'#fff4e4','none',0,13))
parts.append(txt(x+top_w/2,top_y+top_h-28,'Theoretical path on deposited coordinates',12,AMBER_DARK,700,'middle'))
# D. Marked host plus modeled hopchain.
x=xs[3]; parts.append(panel(x,top_y,top_w,top_h,'D','Hopchain on paired host','Same single-edge path with both virtual anchors shown'))
trace,p=draw_trace((x+34,top_y+120,top_w-68,top_h-166),base=TEAL_DARK,width=5.8,color_by_segment=True)
parts.append(trace)
a=p[ca.index(site_a)]; bpt=p[ca.index(site_b)]
parts.append(line(a[0],a[1],bpt[0],bpt[1],stroke=AMBER,width=4.4,extra=marker_id()))
parts.append(anchor(*a,'62',dx=-41,dy=-20,radius=8))
parts.append(anchor(*bpt,'65',dx=13,dy=28,radius=8))
parts.append(zoom_detail((x+330,top_y+320,170,140),'marked'))
parts.append(rect(x+27,top_y+top_h-46,top_w-54,26,TEAL_LIGHT,'none',0,13))
parts.append(txt(x+top_w/2,top_y+top_h-28,'Model assumption · no electron transfer measured',12,TEAL_DARK,700,'middle'))

# Three wider panels on the second row.
bot_y, bot_h, bot_w = 755, 600, 696
bx=[72,802,1532]
# E. Full-protein overlay, exact coincident deposited trace.
x=bx[0]; parts.append(panel(x,bot_y,bot_w,bot_h,'E','Whole-protein overlay','Original and sidecar-paired host share identical coordinate bytes'))
trace,p=draw_trace((x+42,bot_y+124,bot_w-84,bot_h-212),base=TEAL_DARK,width=6.6,color_by_segment=True)
parts.append(trace)
# The dashed amber overlay is exactly coincident: it visualizes metadata marking, not a changed fold.
trace2,_=draw_trace((x+42,bot_y+124,bot_w-84,bot_h-212),base=AMBER,width=3.0,opacity=.92,dashed=True)
parts.append(trace2)
parts.append(line(x+48,bot_y+bot_h-54,x+100,bot_y+bot_h-54,TEAL_DARK,6))
parts.append(txt(x+109,bot_y+bot_h-49,'original',14,INK,500))
parts.append(line(x+214,bot_y+bot_h-54,x+266,bot_y+bot_h-54,AMBER,3,'stroke-dasharray="7 5"'))
parts.append(txt(x+275,bot_y+bot_h-49,'sidecar pairing',14,INK,500))
parts.append(rect(x+470,bot_y+bot_h-75,195,38,TEAL_LIGHT,'none',0,19))
parts.append(txt(x+567,bot_y+bot_h-50,'Δ coordinates = 0 Å',13,TEAL_DARK,700,'middle'))
# F. Hopchain overlay, enlarged region plus protein context.
x=bx[1]; parts.append(panel(x,bot_y,bot_w,bot_h,'F','Hopchain overlay','Original path and sidecar-paired path coincide at the same two sites'))
trace,p=draw_trace((x+42,bot_y+124,bot_w-84,bot_h-210),base='#d3dedc',opacity=.9,width=5.2)
parts.append(trace)
a=p[ca.index(site_a)]; bpt=p[ca.index(site_b)]
# Create a visible callout ring at true coordinates and exact-overlap dual route.
parts.append(line(a[0],a[1],bpt[0],bpt[1],stroke=TEAL_DARK,width=8,extra=marker_id('teal')))
parts.append(line(a[0],a[1],bpt[0],bpt[1],stroke=AMBER,width=3.2,extra='stroke-dasharray="7 5"'+marker_id()))
parts.append(anchor(*a,radius=8)); parts.append(anchor(*bpt,radius=8))
parts.append(zoom_detail((x+430,bot_y+302,210,170),'overlay'))
parts.append(line(x+46,bot_y+bot_h-55,x+95,bot_y+bot_h-55,TEAL_DARK,6))
parts.append(txt(x+104,bot_y+bot_h-50,'original hop',13,INK,500))
parts.append(line(x+222,bot_y+bot_h-55,x+271,bot_y+bot_h-55,AMBER,3,'stroke-dasharray="7 5"'))
parts.append(txt(x+280,bot_y+bot_h-50,'HopID hop',13,INK,500))
parts.append(txt(x+bot_w-24,bot_y+bot_h-50,'1 edge · 2 assumed sites',13,MUTED,600,'end'))
# G. Encrypted message decode pipeline.
x=bx[2]; parts.append(panel(x,bot_y,bot_w,bot_h,'G','Decode the encoded message','AES-256-GCM payload · 424 ordered one-bit sidecars · exact recovery'))
# Encrypted byte preview.
parts.append(rect(x+27,bot_y+105,bot_w-54,116,'#f3f6f5',FAINT,1,12))
parts.append(txt(x+47,bot_y+133,'CIPHERTEXT + TAG  ·  FIRST 16 BYTES',13,TEAL_DARK,700,extra='letter-spacing=".7"'))
parts.append(txt(x+47,bot_y+169,'7d679f5c 2b949712 a140e0f1 011364d…',20,INK,700,family='Menlo, Consolas, monospace'))
parts.append(txt(x+47,bot_y+198,'13 B ciphertext + 16 B GCM tag  ·  12 B nonce kept in frame',13,MUTED,400))
# Chevron/down connector.
parts.append(f'<path d="M {x+bot_w/2} {bot_y+224} L {x+bot_w/2} {bot_y+246}" fill="none" stroke="{MUTED}" stroke-width="2.3" marker-end="url(#arrow-teal)"/>')
# Actual first 40 bits of the actual logical sidecar frame (magic + nonce + ciphertext/tag).
parts.append(txt(x+30,bot_y+267,'ORDERED FRAME BITS',12,TEAL_DARK,700,extra='letter-spacing=".9"'))
parts.append(txt(x+bot_w-30,bot_y+267,'53-byte frame → 424 sidecars',12,MUTED,600,'end'))
bit_y=bot_y+281
cell_w=13.8; cell_gap=2.2; start=x+29
for i,bit in enumerate(bits[:40]):
    xx=start+i*(cell_w+cell_gap)
    fill=TEAL_DARK if bit=='1' else '#e4efed'
    fg='#ffffff' if bit=='1' else TEAL_DARK
    parts.append(rect(round(xx,1),bit_y,cell_w,25,fill,'none',0,4))
    parts.append(txt(xx+cell_w/2,bit_y+17,bit,11,fg,700,'middle',family='Menlo, Consolas, monospace'))
parts.append(txt(x+bot_w-29,bit_y+48,'… 384 more bits',12,MUTED,400,'end'))
# Receiver actions.
parts.append(line(x+bot_w/2,bot_y+340,x+bot_w/2,bot_y+365,TEAL_DARK,2.4,marker_id('teal')))
parts.append(rect(x+28,bot_y+371,bot_w-56,52,TEAL_LIGHT,'none',0,10))
parts.append(txt(x+bot_w/2,bot_y+393,'VERIFY SIDECARS  →  REASSEMBLE FRAME  →  DECRYPT',13,TEAL_DARK,700,'middle'))
parts.append(txt(x+bot_w/2,bot_y+414,'Recipient-held key · AES-GCM authentication succeeds',12,MUTED,400,'middle'))
parts.append(line(x+bot_w/2,bot_y+430,x+bot_w/2,bot_y+451,TEAL_DARK,2.4,marker_id('teal')))
parts.append(rect(x+96,bot_y+459,bot_w-192,75,'#e2f2e9','#a8d5bc',1.2,13))
parts.append(txt(x+bot_w/2,bot_y+489,'RECOVERED MESSAGE',12,TEAL_DARK,700,'middle',extra='letter-spacing="1.1"'))
parts.append(txt(x+bot_w/2,bot_y+520,'MEET AT 09:30',25,INK,700,'middle',family='Menlo, Consolas, monospace'))
parts.append(txt(x+bot_w/2,bot_y+548,'13/13 plaintext bytes recovered exactly',13,TEAL_DARK,600,'middle'))
parts.append(txt(x+bot_w/2,bot_y+578,'Wire: 1,384,838 B sidecars + 880 B envelope = 1,385,718 B',12,TEAL_DARK,600,'middle'))

# Bottom claim boundary / attribution strip.
parts.append(line(72,1390,W-72,1390,FAINT,1.6))
parts.append(txt(72,1424,'INTERPRETATION',12,TEAL_DARK,700,extra='letter-spacing="1.1"'))
parts.append(txt(220,1424,'PDB 1HRC is an experimental X-ray structure (1.90 Å). A62/A65 are hypothetical virtual anchors; the one-hop Marcus path is modeled.',14,INK,500))
parts.append(txt(220,1451,'Protein coordinates remain unchanged. No metal assignment or physical electron transfer is claimed. Heme Fe is shown only as context in panel A.',14,MUTED,400))
parts.append(txt(220,1478,'Companion wire excludes the 111,213-byte PDB; sending both gives a 1,496,931-byte pair.',14,MUTED,400))
parts.append(txt(W-72,1424,'PDB: 1HRC',13,TEAL_DARK,700,'end'))
parts.append(txt(W-72,1451,'SHA-256 7d2156aa30fa67f…',12,MUTED,400,'end',family='Menlo, Consolas, monospace'))
parts.append('</svg>')
svg='\n'.join(parts)+'\n'
out_svg=OUT/'hopid-nature-toc-seven-panel.svg'
out_svg.write_text(svg)
print(out_svg)
print(f'PDB C-alpha atoms={len(ca)} sites=A:CA:62 {site_a["xyz"]}, A:CA:65 {site_b["xyz"]}')
print(f'Frame length={len(frame)} bytes, sidecars={len(bits)}, nonce={nonce.hex()}, preview={run["ciphertext_preview_hex"]}')
