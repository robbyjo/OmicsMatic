/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Font;
import java.awt.font.FontRenderContext;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Editable, original vector diagrams of an atlas assembly and its evidence. */
final class AtlasDiagramCli {
    private AtlasDiagramCli() {}

    static final String HELP = """
            atlas-diagram draw --input cohorts.tsv --out NEW [--title TEXT] [--method TEXT]
              [--source TEXT] [--note TEXT] [--palette marine|violet]
              [--studies studies.tsv] [--study-totals cells,samples,participants]
              Provide one row each for reference, query and atlas in columns
              role, label, tissue, condition, cells, samples, participants, mapped.
              Use NA for unavailable counts and prefix estimated cell counts with ~.
              Only query may have mapped cells. Study rows use study, tissue, condition,
              cells, samples and participants with exact counts. Outputs are atlas.svg
              and, if supplied, studies.svg and study-sums.tsv. Never infer unique people
              from study sums. See docs/literature/atlas-diagram.md for examples.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("draw")) throw new IllegalArgumentException("Use atlas-diagram draw");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input","title","method","source","note","palette","studies","study-totals","out"));
            return VariantScoreAnalysis.execute("atlas-diagram", "draw", opts, out, err,
                    (dir, manifest, warnings) -> draw(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See atlas-diagram --help.");
            return 2;
        }
    }

    private static String plain(String s) throws IOException {
        if (s.isBlank() || s.length() > 300 || s.codePoints().anyMatch(c -> Character.isISOControl(c)
                || c == 0xfffe || c == 0xffff || Character.getType(c) == Character.FORMAT))
            throw new IOException("Use printable single-line labels of 1 to 300 characters");
        return s.strip();
    }

    private static String xml(String s) {
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;");
    }

    private static String fmt(long value) { return String.format(Locale.ROOT, "%,d", value); }

    private record Count(long value, boolean estimate) {
        String show() { return value < 0 ? "—" : (estimate ? "≈" : "") + fmt(value); }
    }

    private static long exact(String s) throws IOException {
        if (!s.matches("[0-9]{1,12}")) throw new IOException("Use unsigned counts with up to 12 digits");
        return Long.parseLong(s);
    }

    private static Count count(CSVRecord row, String column, boolean study) throws IOException {
        String text = field(row, column);
        if (!study && text.equals("NA")) return new Count(-1, false);
        boolean estimate = !study && Set.of("cells","mapped").contains(column) && text.startsWith("~");
        return new Count(exact(estimate ? text.substring(1) : text), estimate);
    }

    private record Entry(String name, String tissue, String condition, Count cells, Count samples,
                         Count participants, Count mapped) {
        String sizes() {
            List<String> fields = new ArrayList<>();
            if (samples.value >= 0) fields.add(samples.show() + (samples.value == 1 ? " sample" : " samples"));
            if (participants.value >= 0) fields.add(participants.show() + (participants.value == 1 ? " participant" : " participants"));
            return String.join(" / ", fields);
        }
    }

    private static Map<String,Entry> load(Path path, boolean studies) throws IOException {
        var rows = new LinkedHashMap<String,Entry>();
        String[] headers = studies ? new String[]{"study","tissue","condition","cells","samples","participants"}
                : new String[]{"role","label","tissue","condition","cells","samples","participants","mapped"};
        try (var csv = open(path, headers)) {
            for (var row : csv) {
                String key = plain(field(row, headers[0]));
                var e = new Entry(studies ? key : plain(field(row, "label")), plain(field(row, "tissue")),
                        plain(field(row, "condition")), count(row,"cells",studies), count(row,"samples",studies),
                        count(row,"participants",studies), studies ? new Count(-1,false) : count(row,"mapped",false));
                if (e.mapped.value >= 0 && (!key.equals("query") ||
                        (e.cells.value >= 0 && e.mapped.value > e.cells.value))) {
                    throw new IOException("Only query may report mapped cells. Verify mapped <= total query cells");
                }
                if (rows.put(key,e) != null) throw new IOException("Remove duplicate " + headers[0] + " " + key);
                if (rows.size() > 100) throw new IOException("Use at most 100 study rows per diagram");
            }
        }
        if (rows.isEmpty() || (!studies && !rows.keySet().equals(Set.of("reference","query","atlas"))))
            throw new IOException("Supply one reference, query and atlas row and avoid empty tables");
        return rows;
    }

    private static final String INK = "#132D40", MUTED = "#445F71", LINE = "#CBD9DE";
    private static final FontRenderContext METRICS = new FontRenderContext(null, true, true);

    private static final class Canvas {
        final String ref, query;
        final StringBuilder body = new StringBuilder();

        Canvas(String palette) {
            boolean purple = palette.equals("violet");
            ref = purple ? "#614393" : "#006D72";
            query = purple ? "#126697" : "#B24C24";
        }

        void rect(int x, int y, int width, int height, String color) {
            body.append("<rect x=\"").append(x).append("\" y=\"").append(y).append("\" width=\"")
                    .append(width).append("\" height=\"").append(height).append("\" fill=\"")
                    .append(color).append("\"/>\n");
        }

        void text(int x, int y, int size, boolean bold, String color, String value) {
            body.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" font-size=\"")
                    .append(size).append("\" font-weight=\"").append(bold ? 700 : 400).append("\" fill=\"")
                    .append(color).append("\">").append(xml(value)).append("</text>\n");
        }

        // Leave space for small font substitutions when opening the SVG in a vector editor.
        int block(int x, int y, int width, int size, boolean bold, String color, String value) {
            Font font = new Font("Arial", bold ? Font.BOLD : Font.PLAIN, size);
            while (!value.isEmpty()) {
                int end = value.length();
                while (end > 0 && font.getStringBounds(value, 0, end, METRICS).getWidth() > width * .9)
                    end = value.offsetByCodePoints(end, -1);
                if (end < value.length() && value.lastIndexOf(' ', end) > 0) end = value.lastIndexOf(' ', end);
                if (end == 0) end = value.offsetByCodePoints(0, 1);
                text(x, y + size, size, bold, color, value.substring(0,end).stripTrailing());
                value = value.substring(end).stripLeading();
                y += size + 8;
            }
            return y;
        }

        void path(String d, String color) {
            body.append("<path d=\"").append(d).append("\" fill=\"none\" stroke=\"").append(color)
                    .append("\" stroke-linejoin=\"round\" stroke-width=\"4\" stroke-linecap=\"round\"/>\n");
        }

        void glyph(int y, boolean reference) {
            String color = reference ? ref : query;
            int[][] dots = {{0,0,13},{-24,-26,9},{10,-33,6},{31,-13,10},{25,20,8},{-9,31,9},{-34,6,7}};
            for (var dot : dots) {
                int x = 109 + (reference ? dot[0] : -dot[0]);
                body.append("<circle fill=\"").append(color).append("\" cx=\"").append(x)
                        .append("\" cy=\"").append(y + dot[1]).append("\" r=\"").append(dot[2]).append("\"/>\n");
                body.append("<circle fill=\"#FFFFFF\" cx=\"").append(x - 1).append("\" cy=\"")
                        .append(y + dot[1] - 1).append("\" r=\"").append(dot[2] / 3).append("\"/>\n");
            }
        }

        void save(Path path, String title, String description, int height) throws IOException {
            String svg = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1440\" height=\"" + height
                    + "\" viewBox=\"0 0 1440 " + height + "\" font-family=\"Arial, sans-serif\" role=\"img\""
                    + " aria-labelledby=\"title desc\"><title id=\"title\">" + xml(title)
                    + "</title><desc id=\"desc\">" + xml(description) + "</desc>\n"
                    + "<rect width=\"1440\" height=\"" + height + "\" fill=\"#FFFFFF\"/>\n" + body + "</svg>\n";
            Files.writeString(path, svg);
        }
    }

    private static int entry(Canvas c, int x, int y, int w, Entry e, String role, String color) {
        c.text(x,y+17,17,true,color,role);
        y = c.block(x,y+27,w,30,true,INK,e.name);
        if (e.cells.value >= 0) {
            y = c.block(x,y+4,w,26,true,color,e.cells.show() + (e.cells.value == 1 ? " cell" : " cells"));
        } else if (e.mapped.value >= 0) {
            y = c.block(x,y+4,w,26,true,color,e.mapped.show() + (e.mapped.value == 1 ? " mapped cell" : " mapped cells"));
        }
        y = c.block(x,y,w,21,false,INK,e.sizes());
        y = c.block(x,y+4,w,19,false,MUTED,e.tissue);
        return c.block(x,y,w,19,false,MUTED,e.condition);
    }

    private static void overview(Canvas c, Path dir, Map<String,Entry> rows, String title, String method,
                                 String source, String note) throws IOException {
        int head = c.block(58,30,1320,44,true,INK,title) + 21;
        c.rect(60,head,1320,2,INK);
        int start = head + 28;
        int end1 = entry(c,181,start,574,rows.get("reference"),"REFERENCE",c.ref);
        int mid1 = (start + end1)/2;
        c.glyph(mid1,true);
        c.rect(60,end1+22,676,1,LINE);
        int end2 = entry(c,181,end1+45,574,rows.get("query"),"QUERY",c.query);
        int mid2 = (end1+45+end2)/2;
        c.glyph(mid2,false);
        int joint = (mid1+mid2)/2;
        c.path("M750 " + mid1 + " C850 " + mid1 + " 808 " + joint + " 906 " + joint,c.ref);
        c.path("M750 " + mid2 + " C850 " + mid2 + " 808 " + joint + " 906 " + joint,c.query);
        c.path("M906 " + joint + " h35 m-13 -13 l13 13 -13 13",INK);
        int end3 = entry(c,980,Math.max(start, joint-98),409,rows.get("atlas"),"EXTENDED ATLAS",INK);
        int y = Math.max(end2,end3) + 27;
        c.rect(60,y,1320,2,INK);
        c.text(60,y+43,18,true,INK,"MAPPING");
        Entry q = rows.get("query");
        String mapped = q.mapped.value < 0 ? "Mapped count unavailable"
                : q.mapped.show() + (q.mapped.value == 1 ? " mapped cell" : " mapped cells");
        if (q.cells.value > 0 && q.mapped.value >= 0 && !q.cells.estimate && !q.mapped.estimate)
            mapped += String.format(Locale.ROOT," (%.1f%% of query)",100.0 * q.mapped.value / q.cells.value);
        String detail = q.cells.value < 0 && q.mapped.value >= 0 ? "Total before mapping unavailable" : mapped;
        y = c.block(230,y+21,1150,22,true,c.query,method + " / " + detail) + 12;
        c.rect(60,y,1320,1,LINE);
        y = c.block(60,y+16,1320,17,false,MUTED,
                "≈ Estimated count     /     Unavailable counts are omitted. Symbols and arrows show roles only.");
        if (!note.isEmpty()) y = c.block(60,y+4,1320,18,false,INK,note);
        y = c.block(60,y+4,1320,17,false,MUTED,source);
        c.save(dir.resolve("atlas.svg"),title,"Reference and query converge on an independently reported atlas. "
                + method + ". " + mapped + ". " + source,y+25);
    }

    private static void ledger(Canvas c, Path dir, Collection<Entry> studies, String source, String expected)
            throws IOException {
        long cells = 0, samples = 0, people = 0, max = 0;
        for (Entry e : studies) {
            cells += e.cells.value;
            samples += e.samples.value;
            people += e.participants.value;
            max = Math.max(max,e.cells.value);
        }
        if (expected != null && !expected.equals(cells + "," + samples + "," + people))
            throw new IOException("Check --study-totals against cells,samples,participants in the study rows");
        try (var table = VariantScoreAnalysis.output(dir,"study-sums.tsv","studies","cells","samples","participants")) {
            table.printRecord(studies.size(),cells,samples,people);
        }
        String title = "Study composition";
        c.text(60,70,40,true,INK,title);
        c.text(60,115,20,false,MUTED,"Rows may mix reference and query. Bars scale to the largest study by cell count.");
        int[] xs = {60,296,571,862,1025,1191,1380};
        String[] names = {"STUDY","TISSUE","CONDITION","SAMPLES","PARTICIPANTS","CELLS"};
        for (int i=0;i<6;i++) c.text(xs[i],171,17,true,c.ref,names[i]);
        int y = 185;
        for (Entry e : studies) {
            c.rect(60,y,1320,1,LINE);
            int bottom = y + 49;
            String[] fields = {e.name,e.tissue,e.condition,e.samples.show(),e.participants.show(),e.cells.show()};
            for (int i=0;i<6;i++) {
                int after = c.block(xs[i],y+10,xs[i+1]-xs[i]-4,18,i==0,INK,fields[i]);
                if (i==5 && max>0) c.rect(xs[5],after+2,(int)Math.round(182.0*e.cells.value/max),5,c.ref);
                bottom = Math.max(bottom,after+12);
            }
            y = bottom;
        }
        c.rect(60,y,1320,2,INK);
        c.text(60,y+38,21,true,INK,"Study sums");
        int bottom = y;
        long[] totals = {samples,people,cells};
        for (int i=0;i<3;i++) bottom = Math.max(bottom,c.block(xs[3+i],y+18,xs[4+i]-xs[3+i],19,true,INK,fmt(totals[i])));
        y = c.block(60,bottom+18,1320,18,false,MUTED,
                studies.size() + " studies. Participant sums may count people in more than one study.");
        y = c.block(60,y+5,1320,17,false,MUTED,source);
        c.save(dir.resolve("studies.svg"),title,"Study rows and their arithmetic sums. " + source,y+25);
    }

    private static void draw(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var pin = input(opts,"input");
        var rows = load(pin.path(),false);
        String title = plain(opts.getOrDefault("title","Atlas assembly"));
        String method = plain(opts.getOrDefault("method","Method unspecified"));
        String source = plain(opts.getOrDefault("source","Source unspecified"));
        String note = opts.containsKey("note") ? plain(opts.get("note")) : "";
        String palette = opts.getOrDefault("palette","marine");
        if (!Set.of("marine","violet").contains(palette)) throw new IOException("Use --palette marine or violet");
        if (!opts.containsKey("source")) warnings.add("Add --source to identify the evidence before publication.");
        if (opts.containsKey("studies")) {
            var studies = input(opts,"studies");
            var entries = load(studies.path(),true);
            ledger(new Canvas(palette),dir,entries.values(),source,opts.get("study-totals"));
            studies.check();
            manifest.put("studies_sha256",studies.sha256());
        } else if (opts.containsKey("study-totals")) throw new IOException("Supply --studies with --study-totals");
        overview(new Canvas(palette),dir,rows,title,method,source,note);
        pin.check();
        manifest.put("cohorts_sha256",pin.sha256());
        manifest.put("study_totals_checked",opts.containsKey("study-totals"));
    }
}
