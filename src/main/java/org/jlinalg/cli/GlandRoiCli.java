/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R046. Calibrated manual outlines and area-based membership of presegmented cells. */
final class GlandRoiCli {
    private GlandRoiCli() {}
    private static final String HEADER = "image_sha256\tum_x\tum_y\tgland\tgroup\tring\trole\tvertex\tx\ty";
    private static final Set<String> GROUPS = Set.of("MUC6+","control");
    private static final String HELP = """
            gland-roi density --format r046|tsv --input TABLE --out NEW [--exclude-image NAME]
              Welch tests of per-gland densities and paired comparisons of image means.
              Use the original regions.csv or long TSV (image gland group area_um2 phenotype count).
              Inspect WARNINGS.md and skipped.tsv. See docs/literature/gland-density.md.
            gland-roi outline --input IMAGE --spacing-um X,Y --out NEW
            gland-roi outline --input IMAGE --outlines outlines.tsv --out NEW
              Open annotate.html locally. Trace each gland, select MUC6+ or control, export TSV.
            gland-roi count --input IMAGE --outlines outlines.tsv --cells markers.tsv --vertices cells.tsv --out NEW
              A single section. Pixel-edge coordinates start at top left. Supply measured diameters,
              corrected marker means and ordered cell contours. Requires centroid inside and >50% area.
              SKIP3 missing input. FAIL2 invalid data. See docs/literature/gland-roi.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "density" -> Set.of("input","format","out","exclude-image");
                case "outline" -> Set.of("input","spacing-um","outlines","out");
                case "count" -> Set.of("input","outlines","cells","vertices","out");
                default -> throw new IllegalArgumentException("Choose outline, count or density");
            };
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            if (args[0].equals("density"))
                return VariantScoreAnalysis.execute("gland-roi","density",opt,out,err,
                        (dir,m,w)->GlandDensity.run(opt,dir,m,w));
            return VariantScoreAnalysis.execute("gland-roi",args[0],opt,out,err,
                    (dir,m,w)->execute(args[0].equals("count"),opt,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See gland-roi --help.");
            return 2;
        }
    }

    record Scale(double x, double y) {}
    record Point(double x, double y) {}
    record Ring(String gland, String group, String id, String role, List<Point> points) {}
    record Section(Scale scale, List<Ring> rings) {}
    record Moments(double area, double x, double y) {}
    record Gland(String name, String group, Area shape, double um2, int[] counts) {}

    private static void execute(boolean count, Map<String,String> opt, Path dir,
                                Map<String,Object> m, List<String> warnings) throws Exception {
        Pin source = input(opt,"input");
        BufferedImage image;
        try (var stream = ImageIO.createImageInputStream(source.path().toFile())) {
            var readers = ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Supply a PNG, JPEG or single-plane TIFF image");
            var reader = readers.next();
            try {
                reader.setInput(stream);
                if (!Set.of("png","jpeg","jpg","tif","tiff").contains(reader.getFormatName().toLowerCase(Locale.ROOT))
                        || reader.getNumImages(true)!=1)
                    throw new IOException("Use one PNG, JPEG or single-plane TIFF section");
                image = reader.read(0);
            } finally { reader.dispose(); }
        }
        int width = image.getWidth(), height = image.getHeight();
        Section section;
        if (count || opt.containsKey("outlines")) {
            if (opt.containsKey("spacing-um")) throw new IOException("Imported outlines already provide calibration. Omit --spacing-um");
            Pin file = input(opt,"outlines");
            section = read(file.path(),source.sha256(),width,height);
            m.put("outlines_sha256",file.sha256());
            file.check();
        } else {
            String[] values = FollowupSupport.required(opt,"spacing-um").split(",",-1);
            if (values.length!=2) throw new IOException("Supply --spacing-um X,Y");
            section = new Section(scale(values[0],values[1]),List.of());
        }
        m.put("section_size_px",List.of(width,height));
        m.put("pixel_spacing_um",List.of(section.scale.x,section.scale.y));
        List<Gland> glands = build(section);
        if (!glands.isEmpty()) save(dir,source.sha256(),section);
        if (count) {
            Pin markers = input(opt,"cells"), vertices = input(opt,"vertices");
            m.put("cells_sha256",markers.sha256());
            m.put("vertices_sha256",vertices.sha256());
            measure(markers.path(),vertices.path(),width,height,glands,dir);
            markers.check();
            vertices.check();
            warnings.add("Review membership.tsv. Counting requires diameter >= 5 um, CD3 > 25, centroid strictly inside "
                    + "and more than half the cell area inside. Group densities pool gland areas within this image.");
        } else {
            editor(dir,source.sha256(),image,section);
            warnings.add("Open annotate.html locally. Trace whole glands and export outlines.tsv before closing. "
                    + "Reopen the TSV with gland-roi outline --outlines or use it with gland-roi count.");
        }
        source.check();
    }

    private static Scale scale(String x, String y) throws IOException {
        double a = number(x,"um_x"), b = number(y,"um_y");
        if (a<=0 || b<=0 || !(a*b>0) || !Double.isFinite(a*b)) throw new IOException("Use finite positive pixel sizes");
        return new Scale(a,b);
    }

    private static String id(CSVRecord row, String name) throws IOException {
        String value = field(row,name);
        if (!value.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,63}"))
            throw new IOException("Invalid "+name+" identifier on row "+row.getRecordNumber());
        return value;
    }

    private static void append(CSVRecord row, List<Point> points, int width, int height) throws IOException {
        double x = number(field(row,"x"),"x"), y = number(field(row,"y"),"y");
        if (positive(field(row,"vertex"),"vertex")!=points.size()+1 || x<0 || x>width || y<0 || y>height)
            throw new IOException("Check consecutive one-based vertex indices and image bounds on row "+row.getRecordNumber());
        points.add(new Point(x,y));
    }

    private static Section read(Path file, String sha, int width, int height) throws IOException {
        var rings = new LinkedHashMap<String,Ring>();
        Scale scale = null;
        try (var table = open(file,HEADER.split("\t"))) {
            for (var r : table) {
                if (!sha.equals(field(r,"image_sha256"))) throw new IOException("Outlines belong to a different image");
                Scale current = scale(field(r,"um_x"),field(r,"um_y"));
                if (scale!=null && !scale.equals(current)) throw new IOException("Inconsistent outline calibration");
                scale = current;
                String key = id(r,"ring"), g = id(r,"gland"), group = field(r,"group"), role = field(r,"role");
                Ring ring = rings.computeIfAbsent(key,k->new Ring(g,group,k,role,new ArrayList<>()));
                if (!GROUPS.contains(group) || (!role.equals("include") && !role.equals("exclude"))
                        || !ring.group.equals(group) || !ring.role.equals(role) || !ring.gland.equals(g))
                    throw new IOException("Check gland, group and role for ring "+key);
                append(r,ring.points,width,height);
            }
        }
        if (rings.isEmpty()) throw new IOException("Trace and export at least one gland");
        return new Section(scale,List.copyOf(rings.values()));
    }

    private static void save(Path dir, String sha, Section section) throws IOException {
        try (var t = output(dir,"outlines.tsv",HEADER.split("\t"))) {
            for (Ring r : section.rings) {
                int i=0;
                for (Point p : r.points) t.printRecord(sha,section.scale.x,section.scale.y,r.gland,r.group,r.id,r.role,++i,p.x,p.y);
            }
        }
    }

    static Area polygon(String name, List<Point> points) throws IOException {
        int n = points.size();
        if (n<3 || new HashSet<>(points).size()!=n) throw new IOException("Use at least three unique vertices without repeats in "+name);
        var path = new Path2D.Double();
        for (int i=0; i<n; i++) {
            Point a=points.get(i), b=points.get((i+1)%n), prev=points.get((i+n-1)%n);
            if (i==0) path.moveTo(a.x,a.y); else path.lineTo(a.x,a.y);
            if (Line2D.ptSegDistSq(a.x,a.y,b.x,b.y,prev.x,prev.y)==0
                    || Line2D.ptSegDistSq(prev.x,prev.y,a.x,a.y,b.x,b.y)==0)
                throw new IOException("Overlapping adjacent edges in "+name);
            for (int j=i+2; j<n; j++) {
                if (i==0 && j==n-1) continue;
                Point c=points.get(j), d=points.get((j+1)%n);
                if (Line2D.linesIntersect(a.x,a.y,b.x,b.y,c.x,c.y,d.x,d.y))
                    throw new IOException("Self-intersection in "+name);
            }
        }
        path.closePath();
        Area result = new Area(path);
        if (result.isEmpty()) throw new IOException("Zero area in "+name);
        return result;
    }

    // Green's theorem with signed subpaths for holes. Translate to avoid cancellation far from the origin.
    static Moments moments(Area shape) {
        if (shape.isEmpty()) return new Moments(0,Double.NaN,Double.NaN);
        Rectangle2D bounds = shape.getBounds2D();
        double ox=bounds.getMinX(), oy=bounds.getMinY(), x=0, y=0, startX=0, startY=0, sum=0, sx=0, sy=0;
        double[] xy = new double[6];
        for (var it=shape.getPathIterator(null); !it.isDone(); it.next()) {
            int kind = it.currentSegment(xy);
            double a=xy[0]-ox, b=xy[1]-oy;
            if (kind==PathIterator.SEG_MOVETO) {
                startX=x=a; startY=y=b;
                continue;
            }
            if (kind==PathIterator.SEG_CLOSE) { a=startX; b=startY; }
            double cross=x*b-a*y;
            sum+=cross; sx+=(x+a)*cross; sy+=(y+b)*cross;
            x=a; y=b;
        }
        return new Moments(Math.abs(sum)*0.5,ox+sx/(3*sum),oy+sy/(3*sum));
    }

    static List<Gland> build(Section section) throws IOException {
        var grouped = new LinkedHashMap<String,List<Ring>>();
        for (Ring ring : section.rings) grouped.computeIfAbsent(ring.gland,k->new ArrayList<>()).add(ring);
        var glands = new ArrayList<Gland>();
        for (var entry : grouped.entrySet()) {
            String name=entry.getKey(), group=entry.getValue().get(0).group;
            Area area=new Area(), holes=new Area();
            for (Ring ring : entry.getValue()) {
                if (!group.equals(ring.group)) throw new IOException("Conflicting groups for gland "+name);
                (ring.role.equals("include") ? area : holes).add(polygon(ring.id,ring.points));
            }
            Area outside = new Area(holes);
            outside.subtract(area);
            if (!outside.isEmpty()) throw new IOException("Exclusion extends outside gland "+name);
            area.subtract(holes);
            double um2 = moments(area).area * section.scale.x * section.scale.y;
            if (!(um2>0) || !Double.isFinite(um2) || !Double.isFinite(1e6/um2))
                throw new IOException("Empty or invalid calibrated area for gland "+name);
            for (Gland other : glands) {
                if (!other.shape.intersects(area.getBounds2D())) continue;
                Area overlap = new Area(other.shape);
                overlap.intersect(area);
                if (!overlap.isEmpty()) throw new IOException("Overlapping glands "+other.name+" and "+name);
            }
            glands.add(new Gland(name,group,area,um2,new int[8]));
        }
        return glands;
    }

    static boolean strictlyInside(Area shape, double cx, double cy) {
        if (!shape.contains(cx,cy)) return false;
        double x=0,y=0,x0=0,y0=0;
        double[] xy = new double[6];
        for (var it=shape.getPathIterator(null); !it.isDone(); it.next()) {
            int kind=it.currentSegment(xy);
            if (kind==PathIterator.SEG_MOVETO) {
                x=x0=xy[0]; y=y0=xy[1];
                continue;
            }
            double a = kind==PathIterator.SEG_CLOSE ? x0 : xy[0], b = kind==PathIterator.SEG_CLOSE ? y0 : xy[1];
            if (Line2D.ptSegDist(x,y,a,b,cx,cy)<=1e-9) return false;
            x=a; y=b;
        }
        return true;
    }

    private static double value(CSVRecord row, String key) throws IOException {
        return number(field(row,key),key);
    }

    private static void measure(Path markers, Path vertices, int width, int height, List<Gland> glands,
                                Path dir) throws IOException {
        var contours = new LinkedHashMap<String,List<Point>>();
        try (var table = open(vertices,"cell","vertex","x","y")) {
            for (var r : table) append(r,contours.computeIfAbsent(id(r,"cell"),k->new ArrayList<>()),width,height);
        }
        try (var table = open(markers,"cell","diameter_um","cd3","cd4","cd8","tcrd");
             var audit = output(dir,"membership.tsv","cell","diameter_um","cd3_positive","cd4_positive","cd8_positive",
                     "tcrd_positive","centroid_x","centroid_y","area_px2","best_gland","fraction_inside","centroid_inside",
                     "decision","assigned_gland")) {
            for (var row : table) {
                String key = id(row,"cell");
                var verticesForCell = contours.remove(key);
                if (verticesForCell==null) throw new IOException("Missing cell shape or duplicate marker row for "+key);
                Area cell = polygon(key,verticesForCell);
                Moments cm = moments(cell);
                if (!(cm.area>0) || !Double.isFinite(cm.x) || !Double.isFinite(cm.y))
                    throw new IOException("Invalid cell geometry for "+key);
                double diameter = value(row,"diameter_um");
                if (diameter<=0) throw new IOException("Require positive measured diameter for "+key);
                boolean cd3 = value(row,"cd3")>25, cd4 = value(row,"cd4")>20;
                boolean cd8 = value(row,"cd8")>10, tcrd = value(row,"tcrd")>10;
                Gland best = null;
                double fraction=0;
                for (Gland gland : glands) {
                    if (!gland.shape.intersects(cell.getBounds2D())) continue;
                    Area clipped = new Area(cell);
                    clipped.intersect(gland.shape);
                    double share = moments(clipped).area / cm.area;
                    if (share>fraction) { best=gland; fraction=share; }
                }
                boolean inside = best!=null && strictlyInside(best.shape,cm.x,cm.y);
                String decision = diameter<5 ? "below_diameter" : !cd3 ? "cd3_negative" : best==null ? "outside"
                        : fraction<=0.5+1e-12 ? "no_majority" : !inside ? "centroid_outside" : "counted";
                boolean counted = decision.equals("counted");
                if (counted) best.counts[(cd4?4:0)+(cd8?2:0)+(tcrd?1:0)]++;
                audit.printRecord(key,diameter,cd3,cd4,cd8,tcrd,cm.x,cm.y,cm.area,best==null?"":best.name,
                        fraction,inside,decision,counted?best.name:"");
            }
        }
        if (!contours.isEmpty()) throw new IOException("Missing markers for "+contours.keySet().iterator().next());
        try (var perGland = output(dir,"glands.tsv","gland","group","area_um2","phenotype","count","cells_per_mm2");
             var summary = output(dir,"groups.tsv","group","n_glands","area_um2","phenotype","count","cells_per_mm2")) {
            for (String group : List.of("MUC6+","control")) {
                var members = glands.stream().filter(g->g.group.equals(group)).toList();
                if (members.isEmpty()) continue;
                double area = members.stream().mapToDouble(Gland::um2).sum();
                for (int subset=-1; subset<8; subset++) {
                    String phenotype = subset<0 ? "CD3+" : "CD3+CD4"+sign(subset,4)+"CD8"+sign(subset,2)+"TCRd"+sign(subset,1);
                    int total=0;
                    for (Gland g : members) {
                        int n = subset<0 ? Arrays.stream(g.counts).sum() : g.counts[subset];
                        perGland.printRecord(g.name,group,g.um2,phenotype,n,n*1e6/g.um2);
                        total+=n;
                    }
                    summary.printRecord(group,members.size(),area,phenotype,total,total*1e6/area);
                }
            }
        }
    }

    private static String sign(int mask, int bit) {
        return (mask&bit)==0 ? "-" : "+";
    }

    private static void editor(Path dir, String sha, BufferedImage image, Section section) throws IOException {
        try (var html = Files.newBufferedWriter(dir.resolve("annotate.html"))) {
            html.write(template(PAGE,sha,image,section.scale));
            html.write("const initial = ");
            new com.google.gson.Gson().toJson(section.rings,html);
            html.write(";\n");
            html.write(template(SCRIPT,sha,image,section.scale));
        }
        if (!ImageIO.write(image,"png",dir.resolve("section.png").toFile()))
            throw new IOException("Export the source as an RGB or grayscale PNG first");
    }

    private static String template(String html, String sha, BufferedImage image, Scale scale) {
        return html.replace("$HEADER",HEADER).replace("$SHA",sha)
                .replace("$X",String.valueOf(scale.x)).replace("$Y",String.valueOf(scale.y))
                .replace("$WIDTH",String.valueOf(image.getWidth())).replace("$HEIGHT",String.valueOf(image.getHeight()));
    }

    private static final String PAGE = """
            <!doctype html>
            <html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
            <meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' file:; script-src 'unsafe-inline'; style-src 'unsafe-inline'">
            <title>Gland outlines · OmicsMatic</title>
            <style>
            *{box-sizing:border-box}body{margin:0;background:#101822;color:#f2f5f3;font:15px/1.45 system-ui,sans-serif}
            header,.row,footer{display:flex;align-items:center;gap:12px;flex-wrap:wrap}
            header,footer{padding:12px 22px;background:#192432;justify-content:space-between}
            header small{letter-spacing:.15em;color:#94b7bb}h1{font-size:21px;margin:0}h2{font-size:16px;margin:0}
            main{display:grid;grid-template-columns:1fr 320px;height:calc(100vh - 140px);min-height:420px}
            #viewport{overflow:auto;display:grid;background:#090e14;padding:12px}
            #sheet{position:relative;margin:auto;flex:none}#photo,svg{display:block;width:100%;height:100%}
            svg{position:absolute;inset:0;touch-action:none;cursor:crosshair}
            aside{background:#15202c;padding:20px;overflow:auto;border-left:1px solid #354553}
            label{display:block;margin-top:10px}input,button,select{font:inherit;color:inherit;background:#233444;padding:8px;border:1px solid #51606b;border-radius:6px}
            button{cursor:pointer}button:hover{border-color:white}input:not([type=range]),select{width:100%}
            button.primary{background:#8ce5ce;color:#09221d;font-weight:650;border-color:transparent}
            button:disabled{opacity:.45;cursor:default}p,small{color:#b4c9d4}aside .row{margin:16px 0;gap:6px}
            #rings{padding:0;list-style:none}li{border-top:1px solid #33424e;display:flex;gap:6px;align-items:center;padding:8px 0}
            li span{flex:1;overflow-wrap:anywhere}li button{font-size:13px;padding:4px}#status{color:#f7e3a4}
            #position{font-variant-numeric:tabular-nums;color:#b4c9d4}
            @media(max-width:760px){main{grid-template-columns:1fr;height:auto}#viewport{height:60vh}}
            </style></head><body>
            <header><div><small>OMICSMATIC / MICROSCOPY</small><h1>Gland outlines</h1></div>
            <div class="row"><label style="margin:0" for="zoom">Zoom</label><input id="zoom" type="range" min="1" max="8" step=".25" value="1">
            <button id="fit">Fit</button><button id="export" class="primary">Export outlines.tsv</button></div></header>
            <main><div id="viewport"><div id="sheet"><img id="photo" alt="Source section" src="section.png" draggable="false">
            <svg id="drawing" viewBox="0 0 $WIDTH $HEIGHT" preserveAspectRatio="none" aria-label="Draw gland boundaries"></svg></div></div>
            <aside><h2>Trace a cross-section</h2>
            <p>Click a series of points or drag freehand. Trace the whole gland. Finish closes the outline. Use the scrollbars when zoomed in.</p>
            <label>Gland ID<input id="gland" maxlength="64" value="G1"></label>
            <label>Epithelium<select id="group"><option value="MUC6+">MUC6 positive</option><option value="control">Neighbouring control</option></select></label>
            <label>Region<select id="role"><option value="include">Include in gland</option><option value="exclude">Exclude from same gland</option></select></label>
            <div class="row"><button id="finish" class="primary">Finish</button><button id="undo">Undo point</button><button id="clear">Clear</button></div>
            <p id="draft"></p><h2>Saved in this tab</h2><ul id="rings"></ul>
            <p>Reuse an ID to combine regions. Exclusions must be within that gland. Export before closing. Reopen the TSV with gland-roi outline to validate or revise it.</p>
            <small>$WIDTH × $HEIGHT px · $X × $Y µm/px</small></aside></main>
            <footer><div id="status" role="status">Draw the first outline on the image.</div><div id="position"></div></footer>
            <script>
            """;

    private static final String SCRIPT = """
            const el=id=>document.getElementById(id), svg=el('drawing'), view=el('viewport');
            const width=$WIDTH,height=$HEIGHT,umX=$X,umY=$Y,sha='$SHA';
            const msg=text=>el('status').textContent=text;
            let saved=initial, points=[], serial=1, active=null, dirty=false;
            function fit() {
              const zoom=Number(el('zoom').value), ratio=zoom*Math.min((view.clientWidth-26)/width,(view.clientHeight-26)/height);
              el('sheet').style.width=width*ratio+'px'; el('sheet').style.height=height*ratio+'px';
            }
            el('zoom').oninput=fit; el('fit').onclick=()=>{el('zoom').value=1;fit()};
            window.onresize=fit;
            function shape(vertices,color,closed,dashed) {
              if(!vertices.length)return;
              const p=document.createElementNS('http://www.w3.org/2000/svg',closed?'polygon':'polyline');
              p.setAttribute('points',vertices.map(v=>v.x+','+v.y).join(' '));
              p.setAttribute('stroke',color);p.setAttribute('stroke-width','2');p.setAttribute('vector-effect','non-scaling-stroke');
              p.setAttribute('fill',closed?color:'none');p.setAttribute('fill-opacity','.10');
              if(dashed)p.setAttribute('stroke-dasharray','5 3');
              svg.append(p);
            }
            function paint() {
              svg.replaceChildren();
              for(const r of saved)shape(r.points,r.group==='control'?'#ffa65e':'#68ffda',true,r.role==='exclude');
              shape(points,'#fff18e',false,false);
              if(points.length){
                const c=document.createElementNS(svg.namespaceURI,'circle'),last=points.at(-1);
                c.setAttribute('cx',last.x);c.setAttribute('cy',last.y);
                c.setAttribute('r',3*width/svg.getBoundingClientRect().width);c.setAttribute('fill','#fff18e');svg.append(c);
              }
              el('draft').textContent=points.length+' vertices in progress';
              el('undo').disabled=el('clear').disabled=!points.length;
              el('finish').disabled=points.length<3;
              el('export').disabled=!!points.length || !saved.length;
            }
            function refresh() {
              const list=el('rings'); list.replaceChildren();
              for (const [i,r] of saved.entries()) {
                const row=document.createElement('li'),text=document.createElement('span'),remove=document.createElement('button');
                text.textContent=r.gland+' · '+r.group+' · '+r.role+' ('+r.points.length+')';
                text.style.color=r.group==='control'?'#ffa65e':'#68ffda';
                remove.textContent='Remove';remove.onclick=()=>{saved.splice(i,1);dirty=true;refresh();msg('Removed '+r.id)};
                row.append(text,remove);list.append(row);
              }
              paint();
            }
            function locate(e) {
              const b=svg.getBoundingClientRect();
              const x=Math.min(width,Math.max(0,width*(e.clientX-b.left)/b.width));
              const y=Math.min(height,Math.max(0,height*(e.clientY-b.top)/b.height));
              el('position').textContent=(x*umX).toFixed(2)+' × '+(y*umY).toFixed(2)+' µm';
              return {x:+x.toFixed(6),y:+y.toFixed(6)};
            }
            function add(e,freehand) {
              const p=locate(e), last=points.at(-1);
              if(last && Math.hypot(last.x-p.x,last.y-p.y)*svg.getBoundingClientRect().width/width<(freehand?2:0.01))return;
              points.push(p);paint();
            }
            svg.onpointerdown=e=>{
              if(e.button!==0 || active!==null)return;
              active=e.pointerId;
              if(e.isTrusted)svg.setPointerCapture(e.pointerId);
              add(e,false);
            };
            svg.onpointermove=e=>{if(active===e.pointerId)add(e,true);else locate(e)};
            svg.onpointerup=svg.onpointercancel=svg.onlostpointercapture=e=>{if(active===e.pointerId)active=null};
            el('undo').onclick=()=>{points.pop();paint()};
            el('clear').onclick=()=>{points=[];paint()};
            function nextGland() {
              let n=1;while(saved.some(r=>r.gland==='G'+n))n++;
              el('gland').value='G'+n;el('role').value='include';
            }
            el('finish').onclick=()=>{
              const gland=el('gland').value,group=el('group').value,role=el('role').value;
              if(!/^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$/.test(gland))return msg('Enter a short ID beginning with a letter or number.');
              if(saved.some(r=>r.gland===gland && r.group!==group))return msg('Use one group for each gland.');
              if(role==='exclude' && !saved.some(r=>r.gland===gland && r.role==='include'))return msg('Include this gland first.');
              if(points.length && points[0].x===points.at(-1).x && points[0].y===points.at(-1).y)points.pop();
              if(points.length<3){paint();return msg('Use at least three vertices.')}
              let id;do{id='R'+serial++}while(saved.some(r=>r.id===id));
              saved.push({gland,group,id,role,points});dirty=true;points=[];
              nextGland();refresh();msg('Saved '+gland+' in this tab. Export the TSV to keep it.');
            };
            function tsv() {
              const rows=['$HEADER'];
              for(const r of saved)r.points.forEach((p,i)=>rows.push([sha,umX,umY,r.gland,r.group,r.id,r.role,i+1,p.x,p.y].join('\\t')));
              return rows.join('\\n')+'\\n';
            }
            el('export').onclick=()=>{
              const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([tsv()],{type:'text/tab-separated-values'}));
              a.download='outlines.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);dirty=false;
              msg('Check the downloaded TSV. Validate with gland-roi outline or gland-roi count.');
            };
            window.onbeforeunload=e=>{if(dirty||points.length){e.preventDefault();e.returnValue=''}};
            nextGland();fit();refresh();
            if(saved.length)msg('Loaded '+saved.length+' outlines. Remove and retrace to revise.');
            </script></body></html>
            """;
}
