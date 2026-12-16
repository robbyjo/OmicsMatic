/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Render a single analysis from supplied regional association and LD results. */
final class LocusZoomNative {
    private LocusZoomNative() { }
    static final String HELP = """
            locuszoom plot --input FILE.tsv[.gz] --region CHROM:START-END --build BUILD --out NEW
              [--lead ID] [--ld LD.tsv[.gz]] [--p-scale raw|neg-log10] [--title TEXT] [--bounds closed|open]
              [--genes REF_FLAT.tsv[.gz]] [--recombination RATES.tsv[.gz]]
              Columns: variant, chromosome, position, p (or neg_log10_p with --p-scale neg-log10).
              Coordinates are one-based. Closed bounds include endpoints; open bounds exclude both.
              Automatic lead ties go to the first input row. In-region missing P values are counted and omitted.
              LD uses snp1, snp2, rsquare (either orientation). Supply matching build and LD population.
              Outputs region.svg, points.tsv and summary.tsv with optional local track tables.
            """;
    private static final Set<String> OPTIONS = Set.of("input","region","build","out","lead","ld","p-scale",
            "title","bounds","genes","recombination");
    record Region(String chrom, long start, long end) {
        static Region parse(String s) throws IOException {
            var match = java.util.regex.Pattern.compile("([^\\s:]+):([0-9]+)-([0-9]+)").matcher(s);
            if (!match.matches()) throw new IOException("Expected a one-based --region CHROM:START-END");
            long start = position(match.group(2), "--region"), end = position(match.group(3), "--region");
            if (start > end) throw new IOException("--region start exceeds its end");
            return new Region(match.group(1),start,end);
        }
    }
    record Point(String id, long pos, String input, BigDecimal value, double y) { }
    record Associations(LinkedHashMap<String,Point> points, Point lead, long outside, long missing) { }
    record Color(String label, String hex) { }
    static final Color NO_LD = new Color("no_ld","#999999");
    static final Color LEAD = new Color("lead","#7D26CD");
    static final List<Color> BINS = List.of(new Color("[0,0.2]","#000080"),new Color("(0.2,0.4]","#87CEFA"),
            new Color("(0.4,0.6]","#00FF00"),new Color("(0.6,0.8]","#FFA500"),new Color("(0.8,1]","#FF0000"));
    private static final List<BigDecimal> CUTS = List.of(new BigDecimal("0.2"),new BigDecimal("0.4"),
            new BigDecimal("0.6"),new BigDecimal("0.8"),BigDecimal.ONE);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("LocusZoom","plot",options,out,err,
                    (dir,manifest,warnings) -> plot(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See locuszoom plot --help.");
            return 2;
        }
    }

    private static void plot(Map<String,String> options, Path dir, Map<String,Object> manifest,
                             List<String> warnings) throws IOException {
        Region region = Region.parse(FollowupSupport.required(options,"region"));
        String build = FollowupSupport.required(options,"build");
        String scale = options.getOrDefault("p-scale","raw");
        String bounds = options.getOrDefault("bounds","closed");
        if (!Set.of("raw","neg-log10").contains(scale)) throw new IOException("Choose --p-scale raw or neg-log10");
        if (!Set.of("closed","open").contains(bounds)) throw new IOException("Choose --bounds closed or open");
        Path input = Path.of(FollowupSupport.required(options,"input"));
        Associations a = readAssociations(input,region,scale.equals("neg-log10"),options.get("lead"),bounds.equals("open"));
        var ld = options.containsKey("ld") ? readLd(Path.of(options.get("ld")),a) : Map.<String,BigDecimal>of();
        var tracks = LocusZoomTracks.load(options,region.chrom,region.start,region.end);
        try (var rows = VariantScoreAnalysis.output(dir,"points.tsv","variant","chromosome","position","input_value",
                "neg_log10_p","is_lead","rsquare","ld_bin","color")) {
            for (Point p : a.points.values()) {
                BigDecimal r2 = ld.get(p.id);
                boolean lead = p == a.lead;
                Color color = color(lead,r2);
                rows.printRecord(p.id,region.chrom,p.pos,p.input,p.y,lead,r2 == null ? "NA" : r2.toString(),color.label,color.hex);
            }
        }
        int nonleadLd = ld.size() - (ld.containsKey(a.lead.id) ? 1 : 0);
        try (var out = VariantScoreAnalysis.output(dir,"summary.tsv","build","chromosome","start","end","bounds","points",
                "lead","lead_position","input_scale","outside_region","missing_p_in_region","nonlead_with_ld","nonlead_without_ld")) {
            out.printRecord(build,region.chrom,region.start,region.end,bounds,a.points.size(),a.lead.id,a.lead.pos,scale,
                    a.outside,a.missing,nonleadLd,a.points.size()-1-nonleadLd);
        }
        if (options.containsKey("ld") && nonleadLd==0 && a.points.size()>1)
            warnings.add("The supplied LD table has no measured pairs linking another plotted marker to the lead.");
        if (a.missing>0) warnings.add(a.missing+" in-region row(s) had a missing P value and were omitted.");
        try (var writer = Files.newBufferedWriter(dir.resolve("region.svg"))) {
            LocusZoomRegionSvg.render(writer,region,options.getOrDefault("title","Regional association"),build,a,ld,tracks);
        }
        tracks.export(dir);
        manifest.put("bounds",bounds);
        for (String option : List.of("input","ld","genes","recombination")) {
            if (options.containsKey(option)) {
                manifest.put(option+"_file",options.get(option));
                manifest.put(option+"_sha256",FollowupSupport.hash(Path.of(options.get(option))));
            }
        }
    }

    static Color color(boolean lead, BigDecimal r2) {
        if (lead) return LEAD;
        if (r2==null) return NO_LD;
        for (int i=0;i<CUTS.size();i++) if (r2.compareTo(CUTS.get(i))<=0) return BINS.get(i);
        throw new IllegalArgumentException("LD exceeds one");
    }

    private static Associations readAssociations(Path file, Region region, boolean logged, String requested,
                                                boolean open) throws IOException {
        var points = new LinkedHashMap<String,Point>();
        long outside=0, missingCount=0, number=1;
        Point best=null;
        try (var in=FollowupSupport.textReader(file)) {
            var h=header(in.readLine(),"variant","chromosome","position",logged ? "neg_log10_p" : "p");
            String line;
            while ((line=in.readLine())!=null) {
                String[] row=fields(line,h.width,++number);
                if (!row[h.index[1]].equals(region.chrom)) { outside++; continue; }
                long pos=position(row[h.index[2]],"row "+number);
                if (pos<region.start || pos>region.end || (open && (pos==region.start || pos==region.end))) {
                    outside++;
                    continue;
                }
                String raw=row[h.index[3]];
                if (missing(raw)) { missingCount++; continue; }
                String id=row[h.index[0]];
                if (missing(id) || id.isBlank()) throw new IOException("Missing variant identifier at row "+number);
                BigDecimal num=decimal(raw,"association at row "+number);
                if (num.signum()<0 || (!logged && (num.signum()==0 || num.compareTo(BigDecimal.ONE)>0)))
                    throw new IOException("Raw P must be in (0,1] and neg_log10_p must be nonnegative; recover the original value at row "+number);
                double y=logged ? num.doubleValue() : minusLog10(num);
                if (!Double.isFinite(y)) throw new IOException("Unrenderable transformed P value at row "+number);
                Point p=new Point(id,pos,raw,num,y==0 ? 0 : y);
                if (points.putIfAbsent(id,p)!=null) throw new IOException("Duplicate in-region variant ID "+id+"; supply one result per tested marker");
                if (best==null || (logged ? num.compareTo(best.value)>0 : num.compareTo(best.value)<0)) best=p;
            }
        }
        if (points.isEmpty()) throw new IOException("No nonmissing association falls within the requested region");
        Point lead=requested==null ? best : points.get(requested);
        if (lead==null) throw new IOException("Requested lead has no plotted association: "+requested);
        return new Associations(points,lead,outside,missingCount);
    }

    private static double minusLog10(BigDecimal p) {
        double normal=p.doubleValue();
        if (normal>=Double.MIN_NORMAL) return -Math.log10(normal);
        String digits=p.unscaledValue().toString();
        int keep=Math.min(16,digits.length());
        double mantissa=Double.parseDouble(digits.substring(0,1)+"."+digits.substring(1,keep));
        long exponent=(long)p.precision()-p.scale()-1;
        return -exponent-Math.log10(mantissa);
    }

    private static Map<String,BigDecimal> readLd(Path file, Associations data) throws IOException {
        var values=new HashMap<String,BigDecimal>();
        String lead=data.lead.id;
        try (var reader=FollowupSupport.textReader(file)) {
            Header h=header(reader.readLine(),"snp1","snp2","rsquare");
            long number=1;
            String line;
            while ((line=reader.readLine())!=null) {
                String[] row=fields(line,h.width,++number);
                String a=row[h.index[0]], b=row[h.index[1]];
                if (!a.equals(lead) && !b.equals(lead)) continue;
                String other=a.equals(lead) ? b : a;
                if (!data.points.containsKey(other) || missing(row[h.index[2]])) continue;
                BigDecimal r=decimal(row[h.index[2]],"LD at row "+number);
                if (r.signum()<0 || r.compareTo(BigDecimal.ONE)>0 || (other.equals(lead) && r.compareTo(BigDecimal.ONE)!=0))
                    throw new IOException("Invalid r-squared for "+lead+" and "+other+" at row "+number);
                BigDecimal previous=values.putIfAbsent(other,r);
                if (previous!=null && previous.compareTo(r)!=0) throw new IOException("Conflicting LD for "+lead+" and "+other);
            }
        }
        return values;
    }

    private record Header(int width,int[] index) { }
    private static Header header(String line,String... names) throws IOException {
        if (line==null) throw new IOException("Missing TSV header");
        String[] fields=line.split("\t",-1);
        var indexes=new HashMap<String,Integer>();
        for (int i=0;i<fields.length;i++) {
            if (fields[i].isBlank() || indexes.putIfAbsent(fields[i],i)!=null) throw new IOException("Blank or duplicate TSV header");
        }
        int[] index=new int[names.length];
        for (int i=0;i<names.length;i++) {
            Integer n=indexes.get(names[i]);
            if (n==null) throw new IOException("Missing TSV column "+names[i]);
            index[i]=n;
        }
        return new Header(fields.length,index);
    }
    private static String[] fields(String line,int width,long number) throws IOException {
        String[] row=line.split("\t",-1);
        if (row.length!=width) throw new IOException("Incorrect TSV column count at row "+number);
        return row;
    }
    private static boolean missing(String s) { return s.isEmpty() || s.equals(".") || s.equals("NA"); }
    private static BigDecimal decimal(String s,String where) throws IOException {
        try { return new BigDecimal(s); }
        catch (NumberFormatException ex) { throw new IOException("Invalid decimal "+where); }
    }
    private static long position(String s,String where) throws IOException {
        try {
            long pos=Long.parseLong(s);
            if (pos>0) return pos;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a positive base position at "+where);
    }
}
