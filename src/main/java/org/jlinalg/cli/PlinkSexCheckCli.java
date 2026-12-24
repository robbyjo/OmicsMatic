/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkSexCheck;
import org.jlinalg.genetics.PlinkSexCheck.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.PlinkSexCheckInputs.*;

/** Java PLINK 1.9 sex-check reports on screened hard calls. No FAM modification. */
final class PlinkSexCheckCli {
    private PlinkSexCheckCli() {}
    static final String HELP = """
        plink-tools --task check-sex --bfile PREFIX --genome-build GRCh37|GRCh38|NCBI36|split --out NEW
          [--mode x|ycount|y-only] [--female-max-f 0.2] [--male-min-f 0.8]
          [--female-max-y 0] [--male-min-y 0 (ycount) or 1 (y-only)] [--p210-sex TSV]
          [--spark-het REPORT] [--extract MARKERS] [--read-freq PLINK.frq] [--nonfounders true|false]
          [--keep-allele-order true|false] [--maf-succ true|false] [--maximum-cells 5000000000]
        Native Java. Review LD pruning, ancestry and frequencies before interpreting a discrepancy.
        Use split only on a correctly labelled non-PAR X panel. No sample is removed or recoded.
        See docs/literature/plink-sexcheck.md. Keep sample reports private.
        """;
    static final Set<String> ALLOWED=Set.of("task","engine","bfile","genome-build","out","options-file",
            "spark-het","mode","female-max-f","male-min-f","female-max-y","male-min-y","p210-sex","extract",
            "read-freq","nonfounders","keep-allele-order","maf-succ","maximum-cells");

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts=parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","check-sex",opts,out,err,
                (dir,log,warnings) -> scan(parsed,dir,log,warnings));
    }

    private static Settings settings(Map<String,String> o) {
        PlinkToolsCli.validateOptions(o,ALLOWED);
        if (!"native".equals(o.getOrDefault("engine","native")))
            throw new IllegalArgumentException("Use --engine native for check-sex");
        Mode mode=switch (o.getOrDefault("mode","x")) {
            case "x" -> Mode.X;
            case "ycount" -> Mode.YCOUNT;
            case "y-only" -> Mode.Y_ONLY;
            default -> throw new IllegalArgumentException("Choose --mode x, ycount or y-only");
        };
        if (mode==Mode.Y_ONLY) {
            for (String k:List.of("female-max-f","male-min-f","read-freq","nonfounders","maf-succ","keep-allele-order"))
                if (o.containsKey(k)) throw new IllegalArgumentException("--"+k+" has no effect with y-only");
        }
        if (mode==Mode.X && (o.containsKey("female-max-y") || o.containsKey("male-min-y")))
            throw new IllegalArgumentException("Choose ycount or y-only for Y thresholds");
        if (o.containsKey("spark-het") && (mode!=Mode.X || o.containsKey("female-max-f") || o.containsKey("male-min-f")))
            throw new IllegalArgumentException("Use the default X thresholds with --spark-het");
        if (mode!=Mode.YCOUNT && o.containsKey("p210-sex"))
            throw new IllegalArgumentException("P210 requires --mode ycount and a phenotype roster");
        return new Settings(mode,number(o,"female-max-f",.2),number(o,"male-min-f",.8),
                integer(o,"female-max-y",0,0,2147483646),
                integer(o,"male-min-y",mode==Mode.Y_ONLY ? 1 : 0,0,2147483646),
                bool(o,"nonfounders",false),bool(o,"keep-allele-order",false),bool(o,"maf-succ",false));
    }

    private static void scan(PlinkToolsCli.Parsed parsed, Path dir, Map<String,Object> log,
                             List<String> warnings) throws Exception {
        var o=parsed.options();
        var opt=settings(o);
        var build=o.getOrDefault("genome-build",opt.mode()==Mode.Y_ONLY ? "split" : "");
        var region=switch(build) {
            case "GRCh37" -> Regions.GRCh37;
            case "GRCh38" -> Regions.GRCh38;
            case "NCBI36" -> Regions.NCBI36;
            case "split" -> Regions.SPLIT;
            default -> throw new IOException("Choose --genome-build GRCh37, GRCh38, NCBI36 or split");
        };
        long bound=Long.parseLong(o.getOrDefault("maximum-cells","5000000000"));
        if (bound<1) throw new IOException("Use a positive --maximum-cells budget");
        String prefix=required(o,"bfile");
        var paths=new TreeMap<String,Path>();
        var pins=new TreeMap<String,String>();
        for (String ext:List.of("bed","bim","fam")) paths.put(ext,Path.of(prefix+"."+ext));
        for (String key:List.of("p210-sex","read-freq","extract","spark-het"))
            if (o.containsKey(key)) paths.put(key,Path.of(required(o,key)));
        for (var input:paths.entrySet()) {
            Path p=input.getValue();
            if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
            if (!Files.isRegularFile(p)) throw new IOException("Expected a regular file for "+input.getKey());
            pins.put(input.getKey(),hash(p));
        }
        log.put("engine","native-java");
        log.put("input_sha256",pins);
        if (parsed.recipeSha256()!=null) log.put("options_sha256",parsed.recipeSha256());
        log.put("genome_build",build);
        log.put("mode",o.getOrDefault("mode","x"));
        log.put("maximum_cells",bound);
        log.put("female_max_f",opt.femaleMaxF()); log.put("male_min_f",opt.maleMinF());
        log.put("female_max_y",opt.femaleMaxY()); log.put("male_min_y",opt.maleMinY());
        log.put("nonfounders",opt.nonfounders()); log.put("keep_allele_order",opt.keepAlleleOrder());
        log.put("maf_succ",opt.mafSucc());
        long heap=Runtime.getRuntime().maxMemory();
        var limits=new PlinkBedDataset.Limits(1_000_000,50_000_000,1,8L<<30,heap/4,16_384);
        try (var bed=PlinkBedDataset.open(Path.of(prefix),Set.of(),limits)) {
            var samples=bed.samples();
            checkFam(paths.get("fam"),samples.size());
            long estimate=samples.size()*240L;
            for (String k:List.of("read-freq","extract","p210-sex","spark-het")) if (paths.containsKey(k))
                estimate=Math.addExact(estimate,Math.multiplyExact(20L,Files.size(paths.get(k))));
            if (estimate>heap/2) throw new IOException("QC tables exceed the heap budget. Increase -Xmx or reduce the panel");
            int[] sex=reported(paths.get("p210-sex"),samples);
            var calc=new PlinkSexCheck(samples,opt);
            var freq=frequencies(paths.get("read-freq"));
            var extract=extract(paths.get("extract"));
            log.put("samples",samples.size());
            log.put("founders",samples.stream().filter(PlinkBedDataset.Sample::founder).count());
            scanMarkers(dir,paths.get("bim"),bed,calc,opt,region,bound,freq,extract,log,warnings);
            calc.validate();
            if (opt.mode()==Mode.YCOUNT && calc.ySites()==0) {
                if (sex!=null) throw new IOException("P210 requires measured Y data. No Y markers were selected");
                warnings.add("No selected Y markers. PLINK ycount uses zero counts here. Verify coverage before interpreting calls.");
            }
            if (sex!=null && calc.ySites()<100)
                warnings.add("Fewer than 100 Y markers were scanned. No sample can reach the P210 Y call threshold.");
            writeSamples(dir,samples.size(),calc,opt.mode(),sex,log,warnings);
            if (paths.containsKey("spark-het"))
                PlinkSparkReview.write(dir,paths.get("spark-het"),samples,calc,log,warnings);
        }
        for (var input:paths.entrySet()) if (!pins.get(input.getKey()).equals(hash(input.getValue())))
            throw new IOException("Input changed during analysis. Restore "+input.getKey());
        warnings.add("Keep individual reports private. Review missingness, LD pruning, ancestry, reported codes and "
                +"allele frequencies before acting on flags. No sample was removed or recoded. "
                +"A discrepancy does not establish a sample swap or determine gender identity.");
    }


    private static void scanMarkers(Path dir, Path bim, PlinkBedDataset bed, PlinkSexCheck calc,
            Settings opt, Regions region, long bound, Map<String,Frequency> frequencies, Set<String> extract,
            Map<String,Object> log, List<String> warnings) throws IOException {
        long rows=0, cells=0, noReference=0, maleHets=0;
        int skippedPar=0, supplied=0, scannedX=0, xMissing=0, limited=0;
        boolean external=!frequencies.isEmpty();
        Set<String> matched=new HashSet<>();
        int listSize=extract==null ? 0 : extract.size();
        Set<String> found=extract==null ? null : new HashSet<>();
        try (var input=PlinkGlmInputs.limited(bim,Files.size(bim));
             var table=VariantScoreAnalysis.output(dir,"variants.tsv","bim_row","chromosome","variant","position",
                    "decision","called","reference_copies","frequency_source","a2_frequency","f_frequency","male_x_hets")) {
            for (String line; (line=line(input))!=null;) {
                if (line.isBlank()) continue;
                rows++;
                String[] v=SPACE.split(line.strip());
                if (v.length!=6) throw new IOException("Malformed BIM row "+rows);
                if (extract!=null) {
                    if (!extract.contains(v[1])) continue;
                    if (!found.add(v[1])) throw new IOException("Repeated requested marker in BIM. Check "+v[1]);
                }
                String chr=chromosome(v[0]);
                if (chr.equals("OTHER")) continue;
                if (opt.mode()==Mode.Y_ONLY && !chr.equals("Y")) continue;
                if (opt.mode()==Mode.X && chr.equals("Y")) continue;
                long pos=Long.parseLong(v[3]);
                if (pos==0 && region!=Regions.SPLIT && chr.equals("X"))
                    throw new IOException("Supply X positions or a pre-split X panel");
                if (pos<0 || chr.equals("XY") || (chr.equals("X") && !region.nonPar(pos))) {
                    if (pos>=0) skippedPar++;
                    table.printRecord(rows,chr,v[1],pos,pos<0 ? "NEGATIVE_POSITION" : "PAR","NA","NA","NA","NA","NA","NA");
                    continue;
                }
                if (v[4].equalsIgnoreCase(v[5]) && !v[4].equals("0") && !v[4].equals("."))
                    throw new IOException("Repeated BIM allele at row "+rows);
                cells+=bed.samples().size();
                if (cells>bound) throw new IOException("Exceeds --maximum-cells. Check the marker list and intended work limit");
                byte[] data=bed.readPackedRow(rows-1);
                if (chr.equals("Y")) {
                    int calls=calc.addY(data);
                    table.printRecord(rows,chr,v[1],pos,"Y_COUNT",calls,"NA","NA","NA","NA","NA");
                    continue;
                }
                scannedX++;
                Frequency entry=frequencies.get(v[1]);
                if (entry!=null && !matched.add(v[1]))
                    throw new IOException("Repeated X marker matches --read-freq. Check "+v[1]);
                Double a2=entry==null ? null : entry.align(v[4],v[5]);
                if (a2!=null) supplied++;
                Locus x=calc.addX(data,a2);
                String source=a2!=null ? "EXTERNAL" : x.referenceCopies()==0 ? "NO_REFERENCE_HALF" :
                        opt.nonfounders() ? "ALL" : "FOUNDERS";
                if (x.referenceCopies()==0 && a2==null && x.called()>0) noReference++;
                maleHets+=x.maleHeterozygotes();
                if (x.decision()==Decision.ALL_MISSING) xMissing++;
                if (x.decision()==Decision.FREQUENCY_LIMIT) limited++;
                table.printRecord(rows,chr,v[1],pos,x.decision(),x.called(),x.referenceCopies(),source,
                        x.a2Frequency(),x.frequency(),x.maleHeterozygotes());
            }
        }
        if (rows!=bed.variantCount()) throw new IOException("BIM row count changed");
        if (extract!=null && found.size()!=listSize)
            throw new IOException((listSize-found.size())+" marker IDs absent from BIM. Check --extract");
        if (external && supplied==0) throw new IOException("No matching frequency records. Check X marker IDs and alleles");
        if (external && supplied<scannedX)
            warnings.add((scannedX-supplied)+" X markers used local estimates. Review frequency_source in variants.tsv before use.");
        if (noReference>0) warnings.add(noReference+" called X markers have no reference copies. PLINK uses frequency 0.5. "
                +"Check founders, ploidy and an appropriate --read-freq file.");
        if (maleHets>0) warnings.add(maleHets+" male-coded heterozygous X calls encountered. They count in F on retained sites "
                +"and are excluded from frequency estimation. Check X boundaries and assay quality.");
        if (region==Regions.SPLIT && opt.mode()!=Mode.Y_ONLY)
            warnings.add("Using chromosome labels without coordinate filtering. Confirm PAR markers were split off X.");
        log.put("bim_rows",rows); log.put("cells",cells); log.put("par_excluded",skippedPar);
        log.put("x_scanned",scannedX); log.put("x_used",calc.xSites()); log.put("y_scanned",calc.ySites());
        log.put("x_all_missing",xMissing); log.put("x_frequency_limit",limited);
        log.put("x_external",supplied); log.put("x_called_no_reference",noReference);
    }

    /** Four significant figures for PLINK consumers. The audit table retains unrounded F. */
    static String reportF(double value) {
        if (Double.isNaN(value)) return "nan";
        if (value==0) return "0";
        // PLINK 1.9 uses ties-to-even with a 5e-11 window in the scaled four-digit value.
        BigDecimal exact=BigDecimal.valueOf(Math.abs(value));
        int shift=4-exact.precision()+exact.scale();
        double scaled=exact.scaleByPowerOfTen(shift).doubleValue();
        double half=Math.floor(scaled)+.5;
        if (Math.abs(scaled-half)<5e-11) scaled=half;
        long digits=(long)Math.rint(scaled);
        BigDecimal f=BigDecimal.valueOf(value<0 ? -digits : digits,shift).stripTrailingZeros();
        int power=f.precision()-f.scale()-1;
        if (power>=-4 && power<4) return f.toPlainString();
        return f.movePointLeft(power).stripTrailingZeros().toPlainString()
                +String.format(Locale.ROOT,"e%+03d",power);
    }

    private static void writeSamples(Path dir, int n, PlinkSexCheck calc, Mode mode, int[] reported,
            Map<String,Object> log, List<String> warnings) throws IOException {
        int problems=0, undefined=0, flagged=0, disagreements=0;
        try (var tab=VariantScoreAnalysis.output(dir,"samples.tsv","FID","IID","PEDSEX","SNPSEX","STATUS",
                        "X_CALLED","X_HET","X_EXPECTED_HET","F","YCOUNT","REASON");
             var report=Files.newBufferedWriter(dir.resolve("plink.sexcheck"));
             var paper=reported==null ? null : VariantScoreAnalysis.output(dir,"p210-review.tsv","FID","IID",
                        "SEX","F","YCOUNT","UNKNOWN_SEX","FEMALE_HIGH_F","MALE_LOW_F","LOW_Y","DECISION")) {
            boolean x=mode!=Mode.Y_ONLY, y=mode!=Mode.X;
            report.write("FID\tIID\tPEDSEX\tSNPSEX\tSTATUS"+(x ? "\tF" : "")+(y ? "\tYCOUNT" : "")+"\n");
            for (int i=0;i<n;i++) {
                Result r=calc.result(i);
                var s=r.sample();
                String status=r.concordant() ? "OK" : "PROBLEM";
                boolean empty=x && Double.isNaN(r.f());
                if (empty) undefined++;
                if (!r.concordant()) problems++;
                String reason=empty ? "NO_OBSERVED_X" : r.inferred()==0 ? "UNRESOLVED" :
                        s.sex()==0 ? "UNKNOWN_PEDSEX" : r.concordant() ? "MATCH" : "DISCORDANT";
                String f=Double.isNaN(r.f()) ? "NA" : Double.toString(r.f());
                tab.printRecord(s.familyId(),s.individualId(),s.sex(),r.inferred(),status,x ? r.calledX() : "NA",
                        x ? r.heterozygotes() : "NA",x ? r.expectedHeterozygotes() : "NA",f,y ? r.yCalls() : "NA",reason);
                report.write(s.familyId()+"\t"+s.individualId()+"\t"+s.sex()+"\t"+r.inferred()+"\t"+status
                        +(x ? "\t"+reportF(r.f()) : "")+(y ? "\t"+r.yCalls() : "")+"\n");
                if (paper!=null) {
                    P210 p=PlinkSexCheck.reviewP210(reported[i],r.f(),r.yCalls());
                    if (reported[i]!=s.sex()) disagreements++;
                    if (p.decision().equals("FLAG_EXCLUSION")) flagged++;
                    paper.printRecord(s.familyId(),s.individualId(),reported[i],f,r.yCalls(),
                            p.unknownSex(),p.femaleHighF(),p.maleLowF(),p.lowY(),p.decision());
                }
            }
        }
        log.put("problems",problems); log.put("no_observed_x",undefined);
        if (problems>0) warnings.add(problems+" of "+n+" rows have STATUS PROBLEM. Review REASON and the full precision "
                +"statistics in samples.tsv. Unknown or unresolved calls are included.");
        if (undefined>0) warnings.add(undefined+" people have no usable X calls. F is unavailable. "
                +"Do not pass a report with nan to RICOPILI or treat these rows as zero.");
        if (reported!=null) {
            log.put("p210_exclusion_flags",flagged);
            log.put("p210_sex_differences",disagreements);
            warnings.add("P210 review uses the separate phenotype roster and unrounded PLINK-style F. "
                    +disagreements+" phenotype codes differ from FAM. "+flagged+" exclusion flags. "
                    +"Check the biobank-specific methods and original X and Y measurements before making exclusions.");
        }
    }
}
