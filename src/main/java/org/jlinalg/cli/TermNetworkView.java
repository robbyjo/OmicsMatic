/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.TermNetwork.Edge;
import org.jlinalg.cli.TermNetwork.Node;
import static java.lang.Math.*;

/** Cluster view with identical positions and data mappings in SVG and Cytoscape.js. */
final class TermNetworkView {
    private static final String[] COLORS = {"#e41a1c","#377eb8","#4daf4a","#984ea3","#ff7f00",
            "#ffff33","#a65628","#f781bf","#b3cde3","#a6d854"};
    private static final String LINE = "#71879a";
    private static final double TAU = 2 * PI;

    private TermNetworkView() {}

    private static final class Group {
        final List<Node> nodes = new ArrayList<>();
        final Map<Integer,Integer> links = new TreeMap<>();
        final int rank;
        double x, y, radius, orbit;

        Group(int rank) { this.rank = rank; }

        void size() {
            nodes.sort(Comparator.comparing((Node n) -> n.p).thenComparing(n -> n.id));
            int n = nodes.size();
            double d = nodes.get(0).diameter;
            orbit = n == 1 ? 0 : (d + 11) / (2 * sin(PI / n));
            radius = orbit + d / 2 + 14;
        }

        // Try tangencies to placed circles, preferring shorter inter-cluster connections.
        void place(List<Group> placed) {
            double best = Double.POSITIVE_INFINITY;
            for (Group anchor : placed) {
                double separation = radius + anchor.radius;
                for (int i = 0; i < 36; i++) {
                    double px = anchor.x + separation * cos(i * TAU / 36);
                    double py = anchor.y + separation * sin(i * TAU / 36);
                    double cost = hypot(px, py * 1.17);
                    for (Group other : placed) {
                        double distance = hypot(px - other.x, py - other.y);
                        if (distance < radius + other.radius - 1e-7) {
                            cost = Double.POSITIVE_INFINITY;
                            break;
                        }
                        cost += links.getOrDefault(other.rank, 0) * distance;
                    }
                    if (cost < best) { best = cost; x = px; y = py; }
                }
            }
            if (!placed.isEmpty() && !Double.isFinite(best)) {
                x = placed.stream().mapToDouble(g -> g.x + g.radius).max().orElseThrow() + radius;
                y = 0;
            }
        }
    }

    static void write(Path dir, List<Node> nodes, List<Edge> edges, String column,
                      BigDecimal threshold, long isolated) throws IOException {
        Map<Integer,Group> byRank = new TreeMap<>();
        double maxScore = nodes.stream().mapToDouble(n -> -log10(n.p.doubleValue())).max().orElseThrow();
        for (Node n : nodes) {
            double score = maxScore > 0 ? -log10(n.p.doubleValue()) / maxScore : 0;
            n.diameter = sqrt(18 * 18 + (44 * 44 - 18 * 18) * score);
            n.color = COLORS[(n.rank() - 1) % COLORS.length];
            byRank.computeIfAbsent(n.rank(), Group::new).nodes.add(n);
        }
        for (Edge e : edges) {
            int a = e.source().rank(), b = e.target().rank();
            if (a != b) {
                byRank.get(a).links.merge(b, 1, Integer::sum);
                byRank.get(b).links.merge(a, 1, Integer::sum);
            }
        }
        var groups = new ArrayList<>(byRank.values());
        groups.forEach(Group::size);
        groups.sort(Comparator.comparingDouble((Group g) -> -g.radius).thenComparingInt(g -> g.rank));
        if (groups.size() <= 64) {
            for (int i = 0; i < groups.size(); i++) groups.get(i).place(groups.subList(0, i));
        } else {
            // For a large atlas, lay out rank groups in rows without searching all circle tangencies.
            double step = 2 * groups.get(0).radius;
            int columns = (int) ceil(sqrt(groups.size()));
            for (int i = 0; i < groups.size(); i++) {
                groups.get(i).x = (i % columns) * step;
                groups.get(i).y = (i / columns) * step;
            }
        }
        double left = groups.stream().mapToDouble(g -> g.x - g.radius).min().orElseThrow();
        double right = groups.stream().mapToDouble(g -> g.x + g.radius).max().orElseThrow();
        double top = groups.stream().mapToDouble(g -> g.y - g.radius).min().orElseThrow();
        double bottom = groups.stream().mapToDouble(g -> g.y + g.radius).max().orElseThrow();
        double w = max(560, right - left), h = max(max(300, bottom - top), 42 + 36 * groups.size());
        for (Group g : groups) {
            for (int i = 0; i < g.nodes.size(); i++) {
                var n = g.nodes.get(i);
                double angle = TAU * i / g.nodes.size() - PI / 2;
                n.x = 32 + g.x + (w - left - right) / 2 + g.orbit * cos(angle);
                n.y = 125 + g.y + (h - top - bottom) / 2 + g.orbit * sin(angle);
            }
        }
        String svg = plot(nodes, edges, byRank.values(), w, h, column, threshold, isolated);
        Files.writeString(dir.resolve("network.svg"), svg);
        Files.writeString(dir.resolve("network.html"), BEFORE + svg + AFTER);
        cytoscape(dir, nodes, edges);
    }

    private static Map<String,Object> fields(Object... pairs) {
        Map<String,Object> map = new LinkedHashMap<>();
        for (int i = 0; i < pairs.length; i += 2) map.put((String) pairs[i], pairs[i + 1]);
        return map;
    }

    private static void cytoscape(Path dir, List<Node> nodes, List<Edge> edges) throws IOException {
        var vertex = new ArrayList<Object>();
        for (Node n : nodes) {
            var data = fields("id",n.id, "label",n.label, "cluster",n.rank(), "clusters",n.clusters(),
                    "adjusted_p",n.p, "genes",n.genes.size(), "degree",n.degree, "diameter",n.diameter, "color",n.color);
            vertex.add(fields("data",data, "position",fields("x",n.x,"y",n.y)));
        }
        var links = new ArrayList<Object>();
        for (Edge e : edges) {
            var data = fields("id","edge-" + links.size(), "source",e.source().id, "target",e.target().id,
                    "shared",e.shared(), "union",e.union(), "jaccard",e.jaccard(), "width",e.width());
            links.add(fields("data", data));
        }
        var style = List.of(
                fields("selector","node", "style",fields("background-color","data(color)",
                        "width","data(diameter)", "height","data(diameter)", "border-width",1, "border-color","#284056")),
                fields("selector","edge", "style",fields("width","data(width)", "line-color",LINE, "opacity",0.45)));
        var document = fields("elements",fields("nodes",vertex,"edges",links),
                "layout",fields("name","preset","fit",false), "style",style);
        try (var out = Files.newBufferedWriter(dir.resolve("network.cyjs"))) {
            new Gson().toJson(document, out);
        }
    }

    private static String escape(String text) {
        return text.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
                .replace("\"","&quot;").replace("'","&apos;");
    }

    private static void text(StringBuilder s, double x, double y, int size, String weight, String color, String label) {
        s.append("<text x='").append(x).append("' y='").append(y).append("' font-size='").append(size)
                .append("' font-weight='").append(weight).append("' fill='").append(color)
                .append("'>").append(escape(label)).append("</text>\n");
    }

    private static String plot(List<Node> nodes, List<Edge> edges, Collection<Group> groups, double w, double h,
                               String column, BigDecimal threshold, long isolated) {
        String ink = "#132b41", muted = "#48637a", teal = "#086f6c";
        int width = (int) ceil(w + 474), height = (int) ceil(h + 221);
        StringBuilder s = new StringBuilder("<svg xmlns='http://www.w3.org/2000/svg' width='").append(width)
                .append("' height='").append(height).append("' viewBox='0 0 ").append(width).append(' ')
                .append(height).append("' font-family='Arial, sans-serif' aria-label='Gene Ontology term network'>\n");
        s.append("<rect width='100%' height='100%' fill='#f8fafc'/>\n");
        text(s, 36, 31, 13, "700", teal, "OMICSMATIC     /     GENE ONTOLOGY");
        text(s, 34, 73, 32, "700", ink, "Shared genes across enriched terms");
        text(s, 36, 101, 16, "400", muted, nodes.size() + " terms    ·    " + edges.size() + " links    ·    "
                + isolated + " isolated    ·    Jaccard > " + threshold);
        text(s, w + 74, 146, 14, "700", teal, "RANK");
        text(s, w + 144, 146, 14, "700", teal, "LEADING TERM BY ADJUSTED P");
        int i = 0;
        for (Group g : groups) {
            Node lead = g.nodes.get(0);
            int y = 184 + 36 * i++;
            s.append("<rect x='").append(w + 76).append("' y='").append(y - 13)
                    .append("' width='13' height='13' rx='3' stroke='#425a71' fill='")
                    .append(lead.color).append("'/>\n");
            text(s, w + 100, y, 15, "700", ink, Integer.toString(g.rank));
            String name = lead.label;
            if (name.codePointCount(0, name.length()) <= 32) {
                text(s, w + 144, y, 14, "400", ink, name);
            } else {
                int end = name.offsetByCodePoints(0, 32);
                int split = name.lastIndexOf(' ', end);
                if (split < 12) split = end;
                String next = name.substring(split).strip();
                if (next.codePointCount(0, next.length()) > 32)
                    next = next.substring(0, next.offsetByCodePoints(0, 31)) + "…";
                text(s, w + 144, y - 7, 14, "400", ink, name.substring(0, split));
                text(s, w + 144, y + 9, 14, "400", ink, next);
            }
        }
        for (Edge e : edges) {
            Node a = e.source(), b = e.target();
            s.append("<line class='edge' data-a='").append(a.id).append("' data-b='").append(b.id)
                    .append("' x1='").append(a.x).append("' y1='").append(a.y)
                    .append("' x2='").append(b.x).append("' y2='").append(b.y)
                    .append("' stroke='").append(LINE).append("' stroke-opacity='0.38' stroke-width='")
                    .append(e.width()).append("'><title>").append(a.id).append(" / ").append(b.id)
                    .append(" · ").append(e.shared()).append(" shared of ").append(e.union()).append(" · J = ")
                    .append(e.jaccard()).append("</title></line>\n");
        }
        for (Node n : nodes) {
            String title = escape(n.id + " · " + n.label + " · Cluster " + n.clusters() + " · " + n.genes.size()
                    + " genes · " + n.degree + " links · " + column + " P = " + n.p);
            s.append("<circle class='node' tabindex='0' data-id='").append(n.id)
                    .append("' aria-label='").append(title).append("' cx='").append(n.x)
                    .append("' cy='").append(n.y).append("' r='").append(n.diameter / 2)
                    .append("' fill='").append(n.color).append("' stroke='#334f69' stroke-width='1'>")
                    .append("<title>").append(title).append("</title></circle>\n");
        }
        s.append("<path stroke='#ccd9e1' d='M36 ").append(height - 77).append("h").append(width - 72).append("'/>\n");
        text(s, 36, height - 47, 15, "700", ink, "Node area");
        text(s, 36, height - 23, 14, "400", muted, "Increases with −log₁₀(" + column + " P)");
        text(s, 373, height - 47, 15, "700", ink, "Line width");
        text(s, 373, height - 23, 14, "400", muted, "Proportional to shared genes / union");
        text(s, w + 74, height - 47, 15, "700", ink, "Color");
        text(s, w + 74, height - 23, 14, "400", muted, "Lowest cluster rank per term");
        return s.append("</svg>\n").toString();
    }

    private static final String BEFORE = """
            <!doctype html><html lang="en"><head><meta charset="utf-8">
            <meta name="viewport" content="width=device-width,initial-scale=1">
            <title>Shared genes across enriched terms</title>
            <style>
            body{font:16px/1.5 system-ui;color:#132b41;background:#e5edf2;margin:0}
            main{max-width:1440px;margin:auto;background:#f8fafc}
            header{position:sticky;top:0;z-index:1;background:white;padding:16px 3%;border-bottom:1px solid #d3dfe8}
            input,button{font:inherit;padding:6px 12px;border:1px solid #587687;border-radius:5px}
            input{width:min(41vw,355px);margin:0 8px}button{color:white;background:#086f6c;cursor:pointer}
            output{display:block;margin-top:8px;overflow-wrap:anywhere}
            svg{display:block;max-width:100%;height:auto}.node{cursor:pointer}
            .node:focus,.node:hover,.active{stroke:#06223b;stroke-width:4}
            .dim{opacity:.08}.lit{stroke:#074c61;stroke-opacity:.9}
            </style></head><body><main><header><label>Find a term<input type="search" placeholder="GO identifier or name"></label>
            <button type="button">Reset</button><output aria-live="polite"></output></header>
            """;

    private static final String AFTER = """
            </main><script>
            const one = s => document.querySelector(s), all = s => [...document.querySelectorAll(s)];
            const nodes = all('.node'), edges = all('.edge'), input = one('input'), note = one('output');
            const info = n => n.getAttribute('aria-label');
            function show(selected) {
              const q = input.value.trim().toLowerCase();
              const visible = new Set(), id = selected && selected.dataset.id;
              for (const n of nodes) if (id ? n === selected : info(n).toLowerCase().includes(q)) visible.add(n.dataset.id);
              const count = visible.size;
              for (const e of edges) {
                const {a,b} = e.dataset;
                const keep = id ? a === id || b === id : visible.has(a) && visible.has(b);
                if (keep && id) {visible.add(a); visible.add(b)}
                e.classList.toggle('dim',!keep);
                e.classList.toggle('lit',!!id && keep);
              }
              for (const n of nodes) {
                n.classList.toggle('dim',!visible.has(n.dataset.id));
                n.classList.toggle('active',n === selected);
              }
              note.textContent = id ? info(selected) : q ? count + ' matching terms' :
                'Select a term to highlight its neighbors. Hover over a link for the shared count. Press Escape to reset.';
            }
            function reset() {input.value=''; show(null)}
            for (const n of nodes) {
              const select = () => {input.value=''; show(n)};
              n.onclick = select;
              n.onkeydown = e => {if (e.key === 'Enter' || e.key === ' ') {e.preventDefault(); select()}};
            }
            input.oninput = () => show(null);
            one('button').onclick = reset;
            document.onkeydown = e => {if (e.key === 'Escape') reset()};
            reset();
            </script></body></html>
            """;
}
