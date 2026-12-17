/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.Path;
import java.util.EnumMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Inspect normalized allele intensities with their supplied genotype assignments. */
final class GentrainReview {
    private GentrainReview() {}
    static final Set<String> OPTIONS=Set.of("calls","loci","clusters","out","marker-column","sample-column",
            "theta-column","r-column","genotype-column");
    static final String HELP="""
            gentrain review --calls POLAR_CALLS --loci LOCUS_IDS.txt [--clusters clusters.tsv] --out NEW
              Supply marker, sample, normalized theta, normalized R and an AA/AB/BB/no-call assignment.
              GenomeStudio Final Reports may instead use Allele1 - AB and Allele2 - AB.
              Column options: --marker-column, --sample-column, --theta-column, --r-column, --genotype-column.
              Outputs include scatter plots, point coordinates and per-class summaries.
            """;
    enum Call { AA, AB, BB, NC, UNREPORTED }
    record Point(double theta,double r,Call call) {
        boolean plottable() {return Double.isFinite(theta) && Double.isFinite(r);}
    }
    record Center(int count,double theta,double r) {}
    static final class Locus {
        final Map<String,Point> points=new LinkedHashMap<>();
        final Map<Call,Center> centers=new EnumMap<>(Call.class);
        boolean inModel;
    }
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path selection=Path.of(FollowupSupport.required(opts,"loci"));
        Path calls=Path.of(FollowupSupport.required(opts,"calls"));
        Map<String,Locus> loci=new LinkedHashMap<>();
        try (var in=GwasE2gTsv.open(selection)) {
            String line;
            while ((line=in.readLine())!=null) {
                if (line.isBlank()) continue;
                String id=line.strip();
                if (id.chars().anyMatch(Character::isISOControl) || loci.putIfAbsent(id,new Locus())!=null)
                    throw new IOException("Invalid or repeated locus in "+selection+": "+id);
            }
        }
        if (loci.isEmpty()) throw new IOException("Select at least one locus, one ID per line");
        readCalls(calls,loci,opts);
        boolean model=opts.containsKey("clusters");
        if (model) {
            Path path=Path.of(opts.get("clusters"));
            readCenters(path,loci);
            manifest.put("cluster_table_sha256",FollowupSupport.hash(path));
        }
        write(dir,loci,model,warnings);
        manifest.put("requested_loci",loci.size());
        manifest.put("input_calls_sha256",FollowupSupport.hash(calls));
        manifest.put("selected_loci_sha256",FollowupSupport.hash(selection));
    }
    private static void readCalls(Path path,Map<String,Locus> loci,Map<String,String> opts) throws IOException {
        try (var reader=GwasE2gTsv.open(path)) {
            var schema=GenomeStudioInputs.header(reader,path);
            var names=schema.names();
            int marker=index(names,opts,"marker-column","marker","SNP Name");
            int sample=index(names,opts,"sample-column","sample","Sample ID","Sample Name");
            int theta=index(names,opts,"theta-column","theta","normalized theta");
            int r=index(names,opts,"r-column","r","normalized r");
            if (theta==r || theta==marker || theta==sample || r==marker || r==sample || sample==marker)
                throw new IOException("Choose distinct marker, sample, normalized theta and normalized R columns");
            for (String key:List.of("theta-column","r-column")) {
                String heading=opts.getOrDefault(key,"").strip().toLowerCase(Locale.ROOT);
                if (Set.of("x raw","y raw","raw x","raw y","red","green").contains(heading))
                    throw new IOException("Export normalized polar coordinates before plotting. Raw signal column: "+heading);
            }
            boolean useAlleles=!opts.containsKey("genotype-column") &&
                    (names.containsKey("Allele1 - AB") || names.containsKey("Allele1...AB"));
            int gt=useAlleles?-1:index(names,opts,"genotype-column","genotype","GType");
            int a1=useAlleles?GenomeStudioInputs.require(names,"Allele1 - AB"):-1;
            int a2=useAlleles?GenomeStudioInputs.require(names,"Allele2 - AB"):-1;
            try (var parser=schema.format().parse(reader)) {
                for (var row:parser) {
                    if (row.size()!=names.size()) throw new IOException("Incorrect call-table width at row "+row.getRecordNumber());
                    String id=row.get(marker);
                    Locus locus=loci.get(id);
                    if (locus==null) continue;
                    String sid=row.get(sample);
                    if (sid.isBlank() || !sid.equals(sid.strip()) || sid.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Missing or invalid sample ID at "+id);
                    double t=coordinate(row.get(theta),true),intensity=coordinate(row.get(r),false);
                    String raw=useAlleles?row.get(a1).strip()+row.get(a2).strip():row.get(gt);
                    Point point=new Point(t,intensity,call(raw));
                    if (locus.points.putIfAbsent(sid,point)!=null)
                        throw new IOException("Repeated sample/locus pair "+sid+" / "+id+". Separate replicate or array batches");
                }
            }
        }
    }
    private static int index(Map<String,Integer> names,Map<String,String> opts,String option,String... aliases) throws IOException {
        return names.get(GentrainQuality.column(names,opts.get(option),List.of(aliases),option));
    }
    private static Call call(String text) throws IOException {
        return switch(text.strip().toUpperCase(Locale.ROOT)) {
            case "AA" -> Call.AA;
            case "AB","BA" -> Call.AB;
            case "BB" -> Call.BB;
            case "NC","NO CALL","NOCALL","NO_CALL","--" -> Call.NC;
            case "",".","NA","N/A","NAN","NULL" -> Call.UNREPORTED;
            default -> throw new IOException("Unknown A/B genotype "+text+". Supply AA, AB, BB or an explicit no-call");
        };
    }
    private static double coordinate(String text,boolean theta) throws IOException {
        String raw=text.strip();
        if (Set.of("",".","NA","N/A","NAN","NULL").contains(raw.toUpperCase(Locale.ROOT))) return Double.NaN;
        double v;
        try {v=Double.parseDouble(raw);} catch (NumberFormatException ex) {throw new IOException("Invalid polar coordinate "+text,ex);}
        if (!Double.isFinite(v) || v<0 || theta && v>1)
            throw new IOException("Expected normalized theta in 0..1 and finite nonnegative R. Received "+text);
        return v;
    }
    private static void readCenters(Path path,Map<String,Locus> loci) throws IOException {
        try (var reader=GwasE2gTsv.open(path)) {
            var schema=GenomeStudioInputs.header(reader,path);
            var columns=schema.names();
            int idColumn=GenomeStudioInputs.require(columns,"marker");
            var calls=List.of(Call.AA,Call.AB,Call.BB);
            int[][] fields=new int[calls.size()][3];
            for (int i=0;i<calls.size();i++) {
                String prefix=calls.get(i).name().toLowerCase(Locale.ROOT);
                fields[i][0]=GenomeStudioInputs.require(columns,prefix+"_n");
                fields[i][1]=GenomeStudioInputs.require(columns,prefix+"_theta_mean");
                fields[i][2]=GenomeStudioInputs.require(columns,prefix+"_r_mean");
            }
            try (var parser=schema.format().parse(reader)) {
                for (var row:parser) {
                    if (row.size()!=columns.size()) throw new IOException("Incorrect cluster-table width at row "+row.getRecordNumber());
                    String id=row.get(idColumn);
                    Locus locus=loci.get(id);
                    if (locus==null) continue;
                    if (locus.inModel) throw new IOException("Duplicate cluster-file marker "+id);
                    locus.inModel=true;
                    for (int i=0;i<calls.size();i++) {
                        int[] f=fields[i];int n=Integer.parseInt(row.get(f[0]));
                        if (n<0) throw new IOException("Negative training count at "+id);
                        if (n>0) {
                            double t=coordinate(row.get(f[1]),true),r=coordinate(row.get(f[2]),false);
                            if (!Double.isFinite(t) || !Double.isFinite(r)) throw new IOException("Missing fitted center at "+id+" "+calls.get(i));
                            locus.centers.put(calls.get(i),new Center(n,t,r));
                        }
                    }
                }
            }
        }
    }
    static Object displayed(double value) {return Double.isFinite(value)?value:"NA";}
    private static final class Stats {
        int total,n;
        double theta,r,ssTheta,ssR;
        void add(Point p) {
            total++;
            if (!p.plottable()) return;
            n++;
            double dt=p.theta-theta,dr=p.r-r;
            theta+=dt/n; r+=dr/n;
            ssTheta+=dt*(p.theta-theta); ssR+=dr*(p.r-r);
        }
        double sd(double ss) {return n>1?Math.sqrt(ss/(n-1)):Double.NaN;}
    }
    private static void write(Path dir,Map<String,Locus> loci,boolean model,List<String> warnings) throws IOException {
        int index=0,empty=0,withoutModel=0,missingCoordinates=0;
        try (var points=VariantScoreAnalysis.output(dir,"points.tsv","marker","sample","genotype","theta","r","plotted");
             var summary=VariantScoreAnalysis.output(dir,"cluster-summary.tsv","marker","genotype","total","plotted",
                     "mean_theta","sd_theta","mean_r","sd_r","training_n","model_theta","model_r");
             var plots=VariantScoreAnalysis.output(dir,"loci.tsv","marker","samples","plotted","model_found","plot")) {
            for (var item:loci.entrySet()) {
                String id=item.getKey();
                Locus locus=item.getValue();
                var groups=new EnumMap<Call,Stats>(Call.class);
                for (Call call:Call.values()) groups.put(call,new Stats());
                int observed=0;
                for (var sample:locus.points.entrySet()) {
                    Point p=sample.getValue();
                    points.printRecord(id,sample.getKey(),p.call,displayed(p.theta),displayed(p.r),p.plottable());
                    groups.get(p.call).add(p);
                    if (p.plottable()) observed++; else missingCoordinates++;
                }
                for (var group:groups.entrySet()) {
                    Stats s=group.getValue();
                    Center c=locus.centers.get(group.getKey());
                    boolean typed=group.getKey()==Call.AA || group.getKey()==Call.AB || group.getKey()==Call.BB;
                    summary.printRecord(id,group.getKey(),s.total,s.n,s.n>0?s.theta:"NA",displayed(s.sd(s.ssTheta)),
                        s.n>0?s.r:"NA",displayed(s.sd(s.ssR)),c!=null?c.count:typed && locus.inModel?"0":"NA",
                        c==null?"NA":c.theta,c==null?"NA":c.r);
                }
                index++;
                String name="NA";
                if (observed>0) {
                    name=String.format(Locale.ROOT,"cluster-%05d.svg",index);
                    GentrainPlot.write(dir.resolve(name),id,locus);
                } else empty++;
                if (model && !locus.inModel) withoutModel++;
                plots.printRecord(id,locus.points.size(),observed,model?locus.inModel:"NA",name);
            }
        }
        if (empty>0) warnings.add(empty+" selected loci had no plottable observations. Inspect loci.tsv and the selected IDs.");
        if (missingCoordinates>0) warnings.add(missingCoordinates+" observations lacked normalized theta or R. Inspect points.tsv before review.");
        if (withoutModel>0) warnings.add(withoutModel+" selected loci were absent from the supplied cluster table. Confirm the array and marker identifiers.");
    }
}
