/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.genetics.AouPrs;
import org.jlinalg.genetics.AouPrs.Mode;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** AoUPRS 0.2.6 single-shot scoring for P191, over a local export in global row allele order. */
final class AouPrsCli implements AouPrsVcf.Visitor {
    static final String HELP = """
            prs-validation aouprs --vcf CALLS.vcf[.gz] --assembly GRCh38 --mode mt|vds-gt|vds-local
              (--weights CSV --trait NAME | --weights-dir DIR) --out NEW
              Use one prepared AoUPRS table or six <trait>_weights.csv files for P191.
              MT skips missing counts at aligned alleles. Both VDS modes assume missing means hom-ref.
              Supply sparse variant rows only for VDS. vds-local accepts projected GT or LGT with LA.
              Read WARNINGS.md, coverage.tsv and loci.tsv before using the score CSVs for calibration.
              See docs/literature/aouprs.md. Confirm the representation, build and relatedness filtering.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("vcf","weights","trait","weights-dir","assembly","mode","out"));
        return VariantScoreAnalysis.execute("prs-validation","aouprs",opts,out,err,
                (dir,log,warnings)->analyze(opts,dir,log,warnings));
    }

    private static final class Trait {
        final String name;
        AouPrs scores;
        int weights, matched;
        long rows, absent, otherAbsent, multi, references;
        Trait(String name) { this.name=name; }
    }

    private static final class Weight {
        final Trait trait;
        final long row;
        final String effect, other;
        final double value;
        final Weight next;
        int hits, aligned;
        Weight(Trait trait, long row, String effect, String other, double value, Weight next) {
            this.trait=trait;
            this.row=row;
            this.effect=effect;
            this.other=other;
            this.value=value;
            this.next=next;
        }
    }

    private final Map<Long,Weight> index=new LinkedHashMap<>();
    private final List<Trait> traits=new ArrayList<>();
    private final Mode mode;
    private String[] ids;
    private long weightRows;
    private AouPrsCli(Mode mode) { this.mode=mode; }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> log, List<String> warnings)
            throws IOException {
        if (!"GRCh38".equals(required(opts,"assembly")))
            throw new IOException("Use GRCh38. Align the input coordinates and alleles before scoring");
        String profile=required(opts,"mode");
        Mode mode=switch (profile) {
            case "mt" -> Mode.MT;
            case "vds-gt" -> Mode.VDS_GT;
            case "vds-local" -> Mode.VDS_LOCAL;
            default -> throw new IOException("Specify --mode mt, vds-gt or vds-local according to the source representation");
        };
        var files=new LinkedHashMap<String,Pin>();
        var vcf=input(opts,"vcf");
        if (opts.containsKey("weights-dir")) {
            if (opts.containsKey("weights") || opts.containsKey("trait"))
                throw new IOException("Use --weights-dir alone or use --weights with --trait");
            Path folder=Path.of(required(opts,"weights-dir")).toAbsolutePath().normalize();
            for (String t:PrsCalibrationInput.TRAITS) files.put(t,Pin.read(folder.resolve(t+"_weights.csv")));
        } else {
            String trait=required(opts,"trait");
            if (!trait.matches("[A-Za-z0-9][A-Za-z0-9_-]{0,79}"))
                throw new IOException("Use a short alphanumeric trait name with optional hyphens or underscores");
            files.put(trait,input(opts,"weights"));
        }
        var hashes=new LinkedHashMap<String,String>();
        hashes.put("vcf",vcf.sha256());
        var scan=new AouPrsCli(mode);
        for (var e:files.entrySet()) {
            hashes.put(e.getKey()+"_weights",e.getValue().sha256());
            scan.readWeights(e.getKey(),e.getValue().path());
        }
        log.put("input_sha256",hashes);
        log.put("method","AoUPRS 0.2.6 single-shot, GRCh38 loci, "+profile);
        log.put("vcf_rows",AouPrsVcf.scan(vcf.path(),mode,scan));
        log.put("samples",scan.ids.length);
        vcf.check();
        for (var pin:files.values()) pin.check();
        warnings.add("Use prefiltered inputs. All matched VCF rows count regardless of FILTER. Match by position only. Review loci.tsv for missing weights, reused positions and allele mismatches. "
                +"Verify GRCh38, participant selection, call representation and allele orientation. Keep participant outputs private.");
        if (mode!=Mode.MT) warnings.add("VDS mode treats every missing entry as homozygous reference. "
                +"Use only a compatible variant_data export. True no-calls can bias the sums.");
        for (Trait t:scan.traits) if (t.matched==0)
            throw new IOException("No overlapping weight loci for "+t.name+". Check build and chromosome names");
        scan.write(dir,warnings);
    }

    private void readWeights(String name, Path file) throws IOException {
        Trait t=new Trait(name);
        traits.add(t);
        try (var table=open(file,CSVFormat.RFC4180,"variant_id","weight","contig","position","effect_allele","noneffect_allele")) {
            for (var r:table) {
                long row=r.getRecordNumber();
                long key=AouPrsVcf.locus(field(r,"contig"),field(r,"position"),row);
                field(r,"variant_id");
                var head=index.get(key);
                for (var w=head; w!=null; w=w.next)
                    if (w.trait==t) throw new IOException("Duplicate weight locus for "+name+" at record "+row
                            +". Resolve the ambiguous annotation before scoring");
                String ea=field(r,"effect_allele"), other=field(r,"noneffect_allele");
                if (ea.equals(other) || ea.equals("NA") || other.equals("NA") || AouPrsVcf.invalidAllele(ea)
                        || AouPrsVcf.invalidAllele(other))
                    throw new IOException("Check effect and noneffect alleles at weight record "+row);
                double value;
                try {
                    value=Double.parseDouble(field(r,"weight"));
                    if (!Double.isFinite(value)) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Use a finite weight at record "+row);
                }
                if (++weightRows*456L>Runtime.getRuntime().maxMemory()*3/4)
                    throw new IOException("Weight index exceeds heap budget. Increase -Xmx or run one trait at a time");
                index.put(key,new Weight(t,row,ea,other,value,head));
                t.weights++;
            }
        }
        if (t.weights==0) throw new IOException("No weight records for "+name);
    }

    @Override public void roster(String[] samples) throws IOException {
        ids=samples;
        if (weightRows*456L+(200L+24L*traits.size())*ids.length>Runtime.getRuntime().maxMemory()*3/4)
            throw new IOException("Score matrix exceeds heap budget. Increase -Xmx or run one trait at a time");
        for (Trait t:traits) t.scores=new AouPrs(mode,ids.length);
    }
    @Override public boolean contains(long locus) { return index.containsKey(locus); }

    @Override public void accept(long locus, List<String> alleles, int[] first, int[] second) {
        for (var w=index.get(locus); w!=null; w=w.next) {
            Trait t=w.trait;
            if (w.hits++==0) t.matched++;
            t.rows++;
            if (alleles.size()>2) t.multi++;
            int effect=alleles.indexOf(w.effect);
            if (effect==0) t.references++;
            if (effect<0) t.absent++;
            else w.aligned++;
            if (!alleles.contains(w.other)) t.otherAbsent++;
            for (int i=0;i<first.length;i++) t.scores.add(i,effect,w.value,first[i],second[i]);
        }
    }

    private void write(Path dir, List<String> warnings) throws IOException {
        try (var report=output(dir,"coverage.tsv","trait","weights","matched_loci","unmatched_loci","joined_rows",
                     "reused_rows","effect_absent","noneffect_absent","reference_effect","multiallelic","missing_calls",
                     "category_differences","samples_without_defined_counts");
             var raw=output(dir,"full-precision.tsv","trait","s","sum_weights","N_variants");
             var loci=output(dir,"loci.tsv","trait","weight_record","joined_rows","rows_with_effect")) {
            for (var head:index.values())
                for (var w=head; w!=null; w=w.next) loci.printRecord(w.trait.name,w.row,w.hits,w.aligned);
            for (Trait t:traits) {
                int empty=0;
                try (var csv=CSVFormat.RFC4180.print(Files.newBufferedWriter(dir.resolve(t.name+"_scores.csv")))) {
                    csv.printRecord("s","sum_weights","N_variants");
                    for (int i=0;i<ids.length;i++) {
                        double sum=t.scores.sum(i);
                        long n=t.scores.count(i);
                        if (n==0) empty++;
                        raw.printRecord(t.name,ids[i],sum,n);
                        csv.printRecord(ids[i],String.format(Locale.ROOT,"%.4e",sum),n);
                    }
                }
                report.printRecord(t.name,t.weights,t.matched,t.weights-t.matched,t.rows,t.rows-t.matched,t.absent,
                        t.otherAbsent,t.references,t.multi,t.scores.missingCalls(),t.scores.categoryDifferences(),empty);
                if (empty>0) warnings.add(t.name+": "+empty+" people have N_variants=0. Their exported zero sums have no defined counts.");
                if (t.weights!=t.matched || t.rows!=t.matched || t.absent+t.otherAbsent>0)
                    warnings.add(t.name+": "+(t.weights-t.matched)+" unmatched weights, "+(t.rows-t.matched)
                            +" repeated position rows, "+t.absent+" rows lacking the effect allele and "+t.otherAbsent
                            +" lacking the noneffect allele. An absent effect contributes a defined zero. Confirm harmonization before use.");
                if (t.multi>0 && mode!=Mode.VDS_LOCAL) warnings.add(t.name+": GT categories differ from exact allele counts for "
                        +t.scores.categoryDifferences()+" calls. Check multiallelic sites before interpreting scores.");
            }
        }
    }
}
