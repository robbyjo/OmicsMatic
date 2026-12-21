/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042. Compare the authors' Figure 4 script with the prose and equation in Methods. */
final class SequenzaFocal {
    private static final int TILE=5_000_000, PAD=1_000_000;
    private static final Pattern RANGE=Pattern.compile("(chr[0-9XY]+):([0-9]+)-([0-9]+)");
    // UCSC hg38.chrom.sizes, canonical chromosomes in numeric, X, Y order.
    private static final int[] LENGTH={0,
            248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,
            138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,
            83257441,80373285,58617616,64444167,46709983,50818468,156040895,57227415};
    static int hg38Length(int chromosome) { return LENGTH[chromosome]; }

    private static final List<String> FIELDS=List.of("tumor_id","segment","narrowest_width",
            "narrowest_majCN","narrowest_minCN","highest_width","highest_majCN","highest_minCN","n_segments");

    private record Region(int chr,int start,int end) {
        String chrom() { return "chr"+(chr==23?"X":chr==24?"Y":Integer.toString(chr)); }
        String label() { return chrom()+":"+start+"-"+end; }

        Region tile() throws IOException {
            if ((start-1)%TILE!=0 || end!=Math.min(start+TILE-1,LENGTH[chr]))
                throw new IOException("Expected a 1-based 5 Mb hg38 tile, including a short terminal tile. Check "+label());
            return this;
        }
    }

    private static Region region(String chrom,String left,String right) throws IOException {
        if (!chrom.matches("chr([1-9]|1[0-9]|2[0-2]|X|Y)"))
            throw new IOException("Use hg38 chromosome names chr1 through chr22, chrX or chrY");
        int chr=switch (chrom) { case "chrX" -> 23; case "chrY" -> 24; default -> Integer.parseInt(chrom.substring(3)); };
        int start=positive(left,"start"),end=positive(right,"end");
        if (end<start || end>LENGTH[chr]) throw new IOException("Invalid hg38 interval on "+chrom);
        return new Region(chr,start,end);
    }

    private record Copy(int width,double major,double minor) {
        double ratio() { return major*1_000_000/width; }
    }

    private static Copy copy(CSVRecord row,String prefix,int width) throws IOException {
        double major=number(field(row,prefix+"majCN"),"majCN"),minor=number(field(row,prefix+"minCN"),"minCN");
        if (width<=0 || minor<0 || major<minor || major>Integer.MAX_VALUE)
            throw new IOException("Check segment width and major/minor copy numbers at row "+row.getRecordNumber());
        return new Copy(width,major,minor);
    }

    private static final class Summary {
        Copy narrow,high;
        int n;
        double maxRatio;

        void include(Copy c) {
            // Strict comparisons preserve the first record for both kinds of ties.
            if (n==0 || c.width<narrow.width) narrow=c;
            if (n==0 || c.major>high.major) high=c;
            maxRatio=Math.max(maxRatio,c.ratio());
            n++;
        }

        static Summary read(CSVRecord row) throws IOException {
            var s=new Summary();
            s.n=positive(field(row,"n_segments"),"n_segments");
            s.narrow=copy(row,"narrowest_",positive(field(row,"narrowest_width"),"narrowest_width"));
            s.high=copy(row,"highest_",positive(field(row,"highest_width"),"highest_width"));
            if (s.narrow.width>s.high.width || s.high.width>=TILE || s.narrow.major>s.high.major
                    || (s.n==1 && !s.narrow.equals(s.high)))
                throw new IOException("Inconsistent focal summary at row "+row.getRecordNumber());
            // The upper bound is highest major CN / minimum width. Equality in either
            // dimension attains it. With two distinct extrema and n=2 both rows are known.
            boolean known=s.n<=2 || s.narrow.width==s.high.width || s.narrow.major==s.high.major;
            s.maxRatio=known?Math.max(s.narrow.ratio(),s.high.ratio()):Double.NaN;
            return s;
        }
    }

    private final Map<Region,Map<String,Summary>> windows=new TreeMap<>(
            Comparator.comparingInt(Region::chr).thenComparingInt(Region::start).thenComparingInt(Region::end));
    private final Map<Integer,List<Region>> centromeres=new HashMap<>();
    private final Map<String,String> cohort=new HashMap<>();
    private final VariantScoreAnalysis.TableWriter audit;
    private int pairs,excluded,unknown;

    private SequenzaFocal(VariantScoreAnalysis.TableWriter audit) { this.audit=audit; }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        boolean summary=opts.containsKey("input");
        if (summary==opts.containsKey("segments") || summary==opts.containsKey("tiles"))
            throw new IOException("Choose --input alone or supply both --segments and --tiles");
        Map<String,Pin> files=new LinkedHashMap<>();
        for (String key:List.of("input","segments","tiles","centromeres","cohort")) {
            if (!opts.containsKey(key)) continue;
            Pin p=input(opts,key);
            files.put(key,p);
            meta.put(key+"_sha256",p.sha256());
        }
        meta.put("study","P042");
        meta.put("source_mode",summary?"summaries":"segments");
        warnings.add("Keep contributions.tsv and excluded.tsv private. They contain tumour identifiers.");
        warnings.add("SUPPLIED SUBSET ONLY. Scores are sums of copies per Mb over the supplied tumours and tiles. "
                +"Check hg38 coordinates and cohort coverage before comparing peaks. CancerVision execution is skipped.");
        warnings.add("P042 definitions differ. The plotting script uses the narrowest segment, the Methods text "
                +"selects the highest copy number, and its equation maximizes the ratio. Check all three columns.");
        try (var audit=output(dir,"excluded.tsv","tumor_id","chrom","start","end","stage","reason")) {
            var analysis=new SequenzaFocal(audit);
            if (files.containsKey("cohort")) analysis.readCohort(files.get("cohort").path());
            else warnings.add("COHORT FILTERS SKIPPED. Supply --cohort to require membership, cellularity >0.20 and tmb >1000.");
            if (files.containsKey("centromeres")) analysis.readCentromeres(files.get("centromeres").path());
            else warnings.add("CENTROMERE FILTERS SKIPPED. Supply --centromeres with the study's hg38 exclusion intervals.");
            if (summary) {
                warnings.add("Summaries cannot verify upstream segment exclusions. Use --segments and --tiles to repeat them.");
                analysis.readSummaries(files.get("input").path());
            } else {
                analysis.readTiles(files.get("tiles").path());
                analysis.readSegments(files.get("segments").path());
            }
            analysis.write(dir,meta,warnings);
        }
        for (Pin p:files.values()) p.check();
    }

    private void readCohort(Path path) throws IOException {
        try (var rows=open(path,"tumor_id","cellularity","tmb")) {
            for (var row:rows) {
                String id=field(row,"tumor_id");
                double purity=number(field(row,"cellularity"),"cellularity"),tmb=number(field(row,"tmb"),"tmb");
                if (purity<0 || purity>1 || tmb<0) throw new IOException("Expected cellularity in [0,1] and nonnegative tmb");
                String reason=purity<=0.20?"cellularity_le_0.20":tmb<=1000?"tmb_le_1000":"";
                if (cohort.put(id,reason)!=null) throw new IOException("Duplicate cohort tumor_id");
                if (cohort.size()>100_000) throw new IOException("Too many cohort rows");
            }
        }
        if (cohort.isEmpty()) throw new IOException("Empty cohort table");
    }

    private void readCentromeres(Path path) throws IOException {
        try (var rows=open(path,"chromosome","exclude_start","exclude_end")) {
            for (var row:rows) {
                Region r=region(field(row,"chromosome"),field(row,"exclude_start"),field(row,"exclude_end"));
                var list=centromeres.computeIfAbsent(r.chr,k->new ArrayList<>());
                if (list.size()>=64) throw new IOException("Too many centromere intervals on "+r.chrom());
                list.add(new Region(r.chr,r.start-PAD,r.end+PAD));
            }
        }
        if (centromeres.isEmpty()) throw new IOException("Empty centromere table");
    }

    private boolean masked(Region r,boolean within) {
        for (var c:centromeres.getOrDefault(r.chr,List.of())) {
            if (within ? r.start>=c.start && r.end<=c.end : r.start<=c.end && r.end>=c.start) return true;
        }
        return false;
    }

    private void exclude(String id,Region r,String stage,String reason) throws IOException {
        audit.printRecord(id,r.chrom(),r.start,r.end,stage,reason);
        excluded++;
    }

    private void readSummaries(Path path) throws IOException {
        try (var rows=open(path,FIELDS.toArray(String[]::new))) {
            for (var row:rows) {
                var m=RANGE.matcher(field(row,"segment"));
                if (!m.matches()) throw new IOException("Use segment labels such as chr1:1-5000000");
                Region tile=region(m.group(1),m.group(2),m.group(3)).tile();
                var members=windows.computeIfAbsent(tile,k->new LinkedHashMap<>());
                if (members.put(field(row,"tumor_id"),Summary.read(row))!=null)
                    throw new IOException("Duplicate tumour and tile summary");
                checkCapacity();
            }
        }
        if (windows.isEmpty()) throw new IOException("Empty focal summary table");
    }

    private void checkCapacity() throws IOException {
        if (++pairs>1_000_000) throw new IOException("More than one million tumour/tile pairs. Process separate chromosome sets.");
    }

    private void readTiles(Path path) throws IOException {
        try (var rows=open(path,"chrom","start","end")) {
            for (var row:rows) {
                Region tile=region(field(row,"chrom"),field(row,"start"),field(row,"end")).tile();
                if (windows.put(tile,new LinkedHashMap<>())!=null) throw new IOException("Duplicate tile "+tile.label());
            }
        }
        if (windows.isEmpty()) throw new IOException("Empty tile table");
    }

    private void readSegments(Path path) throws IOException {
        try (var rows=open(path,"tumor_id","#CHROM","start_pos","end_pos","majCN","minCN")) {
            for (var row:rows) {
                if (row.getRecordNumber()>10_000_000) throw new IOException("Too many input segments");
                String id=field(row,"tumor_id");
                Region seg=region(field(row,"#CHROM"),field(row,"start_pos"),field(row,"end_pos"));
                Copy c=copy(row,"",seg.end-seg.start);
                if (c.width>=TILE) { exclude(id,seg,"segment","width_ge_5000000"); continue; }
                if (masked(seg,true)) { exclude(id,seg,"segment","within_padded_centromere"); continue; }
                // Inclusive overlap, with full (end - start) width even across a tile boundary.
                boolean hit=false;
                for (int pos=1+(seg.start-1)/TILE*TILE;pos<=seg.end;pos+=TILE) {
                    Region tile=new Region(seg.chr,pos,Math.min(pos+TILE-1,LENGTH[seg.chr]));
                    var members=windows.get(tile);
                    if (members==null) continue;
                    hit=true;
                    Summary s=members.get(id);
                    if (s==null) {
                        checkCapacity();
                        s=new Summary();
                        members.put(id,s);
                    }
                    s.include(c);
                }
                if (!hit) exclude(id,seg,"segment","outside_supplied_tiles");
            }
            if (rows.getRecordNumber()==0) throw new IOException("Empty segment table");
        }
    }

    private void write(Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        int scored=0,used=0;
        try (var out=output(dir,"focal.tsv","chrom","start","end","n_tumors","script_score","highest_score","max_ratio_score");
             var parts=output(dir,"contributions.tsv","tumor_id","segment","narrowest_width","narrowest_majCN",
                     "narrowest_minCN","highest_width","highest_majCN","highest_minCN","n_segments",
                     "script_ratio","highest_ratio","max_ratio")) {
            for (var entry:windows.entrySet()) {
                Region tile=entry.getKey();
                boolean centromere=masked(tile,false);
                double script=0,highest=0,max=0;
                int count=0;
                for (var member:entry.getValue().entrySet()) {
                    String id=member.getKey();
                    Summary s=member.getValue();
                    String reason=cohort.isEmpty()?"":cohort.getOrDefault(id,"not_in_cohort");
                    if (reason.isEmpty() && s.n<=1) reason="single_segment";
                    if (reason.isEmpty() && centromere) reason="overlaps_padded_centromere";
                    if (reason.isEmpty() && tile.chr==24) reason="chrY";
                    if (!reason.isEmpty()) { exclude(id,tile,"tile",reason); continue; }
                    Copy a=s.narrow,b=s.high;
                    parts.printRecord(id,tile.label(),a.width,a.major,a.minor,b.width,b.major,b.minor,s.n,
                            a.ratio(),b.ratio(),available(s.maxRatio));
                    script+=a.ratio();
                    highest+=b.ratio();
                    max+=s.maxRatio;
                    if (Double.isNaN(s.maxRatio)) unknown++;
                    count++;
                }
                if (count>0) {
                    out.printRecord(tile.chrom(),tile.start,tile.end,count,script,highest,available(max));
                    scored++;
                    used+=count;
                }
            }
        }
        meta.put("scored_tiles",scored);
        meta.put("contributions",used);
        meta.put("excluded_rows",excluded);
        meta.put("unknown_max_ratio_contributions",unknown);
        if (unknown>0) warnings.add("MAXIMUM UNAVAILABLE for "+unknown+" contributions and their tile totals. "
                +"Supply all cleaned segments to calculate the equation's maximum ratio.");
        if (excluded>0) warnings.add("Review excluded.tsv for the first exclusion of each omitted segment or tumour/tile pair.");
        if (used==0) warnings.add("NO_RESULT. No supplied tumour/tile pair passed. Check the grid, filters and segment counts.");
    }

    private static Object available(double value) {
        return Double.isNaN(value)?"NA":value;
    }
}
