/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.genetics.ChainLiftover;
import org.jlinalg.genetics.GenomicIntervals.Interval;
import org.jlinalg.sequence.FastaIndexes;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** P191. Lift the pinned eMERGE weights and carry forward the *effect* allele and coefficient. */
final class EmergeWeights {
    private EmergeWeights() {}

    static final String HELP = """
            prs-validation emerge --input-dir DIR [--trait NAME] --chain grch37_to_grch38.over.chain.gz
              --target hg38.fa --negative complement|exclude --indels anchor|exclude --out NEW
              Read one or all six original eMERGE tables at revision 1bb585b. Use the Hail chain
              and an uncompressed GRCh38 FASTA. Review mapping.tsv, coverage.tsv and WARNINGS.md.
              Anchor checking alone cannot confirm normalized indel representation. Use -Xmx2g.
              See docs/literature/emerge-weights.md for sources and scoring with aouprs.
            """;
    private static final String CHAIN = "bde476e07796562c4f4568d1fa7d292900241ef571e48030f2ac1aa7ede4c206";
    private static final String LDL = "hypercholesterolemia";
    // A positional interpretation of the duplicate column names is only justified for this revision.
    private static final Map<String,String> MODELS = Map.of(
            "asthma", "7446db875deb97b07fc32e4abf6cb36c96dd1073d792971d648823614d43e8f9",
            "ckd", "a05fb8ed8332ae6bfdc8776327fdd2a66d7d071dcb94dc85926b9723e00660e4",
            "coronary_heart_disease", "fe7b8c82f44157b6f0503fa9a3e64669a43bc8c78db0c257e36c3d67d7d8617b",
            LDL, "805fa76c7d7e6b2f79a865bf04bc13f59c3a70831a6c679ed1482926b2197a3b",
            "breast_cancer", "f6f382ec008dde2beb623be3d3929f0fd3f055c6d03f0f8abc4c99fea5f2fc5c",
            "prostate_cancer", "82d2dcd57a7efefd08e124af5d0bdca84d2dd5411d2006c0f4611e38b2cd19a5");

    static int run(String[] args, PrintStream out, PrintStream err) {
        var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("input-dir","trait","chain","target","negative","indels","out"));
        return VariantScoreAnalysis.execute("prs-validation","emerge",options,out,err,
                (dir,log,warnings) -> prepare(options,dir,log,warnings));
    }

    private static void prepare(Map<String,String> opts, Path dir, Map<String,Object> log, List<String> warnings)
            throws IOException {
        String strand = required(opts,"negative"), indels = required(opts,"indels");
        if (!Set.of("complement","exclude").contains(strand) || !Set.of("anchor","exclude").contains(indels))
            throw new IOException("Choose --negative complement or exclude and --indels anchor or exclude");
        var folder = Path.of(required(opts,"input-dir")).toAbsolutePath().normalize();
        List<String> traits = opts.containsKey("trait") ? List.of(required(opts,"trait")) : PrsCalibrationInput.TRAITS;
        var models = new LinkedHashMap<String,Pin>();
        for (String trait : traits) {
            if (!MODELS.containsKey(trait)) throw new IOException("Choose an eMERGE trait from " + PrsCalibrationInput.TRAITS);
            Pin file = Pin.read(folder.resolve(trait + "_PRS_weights.txt"));
            if (!file.sha256().equals(MODELS.get(trait)))
                throw new IOException("Unverified " + trait + " weights. Restore the original bytes at Broad revision 1bb585b"
                        + " without line ending changes. Do not infer the effect allele from repeated column names");
            models.put(trait,file);
            log.put(trait+"_sha256",file.sha256());
        }
        var chain = input(opts,"chain");
        if (!chain.sha256().equals(CHAIN))
            throw new IOException("Use the pinned Hail GRCh37 to GRCh38 chain from docs/literature/emerge-weights.md");
        var fasta = input(opts,"target");
        var summary = ChainLiftover.inspect(chain.path());
        var mapping = new ChainLiftover(chain.path(),summary.fromLengths(),summary.toLengths());
        var index = FastaIndexes.build(fasta.path());
        for (var contig : summary.toLengths().entrySet()) {
            if (!primary(contig.getKey())) continue;
            if (!index.hasIndexEntry(contig.getKey()) ||
                    index.getIndexEntry(contig.getKey()).getSize()!=contig.getValue())
                throw new IOException("Supply the GRCh38 primary chromosomes with exact lengths. Check "+contig.getKey());
        }
        log.put("chain_sha256", chain.sha256());
        log.put("target_sha256", fasta.sha256());
        log.put("method","GRCh37 to GRCh38 one-based point liftover, minMatch=0.95");
        log.put("negative",strand);
        log.put("indels",indels);
        warnings.add("Review coverage.tsv and mapping.tsv before scoring. Check the target FASTA, exclusions, "
                +"effect alleles, strand policy and VCF representation. P191 did not specify its full conversion rules. "
                +"These are the full weight lists before projection. No eMERGE cohort site filter or APOL1 adjustment is applied.");
        try (var genome = new IndexedFastaSequenceFile(fasta.path(),index);
             var report = output(dir,"mapping.tsv","trait","source_row","variant_id","target_contig","target_position",
                     "strand","source_effect","column6","target_base","status","weight_record");
             var totals = output(dir,"coverage.tsv","trait","input","unmapped","nonprimary","collision_rows",
                     "negative","indels","effect_disagreements","base_mismatches","exported","excluded")) {
            Bases bases = new Bases(genome,summary.toLengths());
            for (var model : models.entrySet()) {
                convert(model.getKey(),model.getValue().path(),mapping,bases::base,strand.equals("complement"),
                        indels.equals("anchor"),dir,report,totals,warnings);
                model.getValue().check();
            }
        }
        chain.check();
        fasta.check();
    }

    private static boolean primary(String chr) {
        return chr.length() <= 5 && chr.startsWith("chr") && !chr.equals("chrM");
    }

    /** Small read-ahead buffer for adjacent loci in the reference, bounded even for unsorted inputs. */
    private static final class Bases {
        private final IndexedFastaSequenceFile fasta;
        private final Map<String,Long> lengths;
        private String contig;
        private long start;
        private byte[] data;
        Bases(IndexedFastaSequenceFile fasta, Map<String,Long> lengths) {
            this.fasta=fasta;
            this.lengths=lengths;
        }
        char base(String chr, long pos) {
            if (!chr.equals(contig) || pos<start || pos-start>=data.length) {
                start=pos;
                contig=chr;
                data=fasta.getSubsequenceAt(chr,start,Math.min(lengths.get(chr),start+65535)).getBases();
            }
            return Character.toUpperCase((char)data[(int)(pos-start)]);
        }
    }

    interface Reference { char base(String contig, long pos); }
    record Source(String id, String chrom, int pos, String effect, String other, String weight, String column6) {
        boolean indel() { return effect.length()!=1 || other.length()!=1; }
    }

    static Source parse(String line, int row, boolean cholesterol) throws IOException {
        String[] f = line.split("\t",-1);
        String[] id = f[0].split(":",-1);
        if (f.length!=7 || id.length!=4 || !id[0].equals(f[3]) || !id[1].equals(f[4])
                || f[5].equals(f[6]) || !(id[2].equals(f[5]) && id[3].equals(f[6])
                                       || id[2].equals(f[6]) && id[3].equals(f[5]))
                || !f[1].equals(f[5]) && !(cholesterol && f[1].equals(f[6])))
            throw new IOException("Conflicting eMERGE fields at data row "+row);
        String other = f[1].equals(f[5]) ? f[6] : f[5];
        try {
            int pos = Integer.parseInt(f[4]);
            if (pos<1 || !Double.isFinite(Double.parseDouble(f[2]))) throw new NumberFormatException();
            return new Source(f[0],f[3],pos,f[1],other,f[2],f[5]);
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid eMERGE position or weight at data row "+row);
        }
    }

    private static String complement(String base) throws IOException {
        return switch (base) {
            case "A" -> "T";
            case "C" -> "G";
            case "G" -> "C";
            case "T" -> "A";
            default -> throw new IOException("Expected a single DNA base");
        };
    }

    static void convert(String trait, Path file, ChainLiftover lift, Reference target, boolean flip, boolean anchor,
                        Path dir, TableWriter report, TableWriter totals, List<String> warnings) throws IOException {
        // Keep every point until collisions are known. No first-hit or last-hit admission.
        var hits = new ArrayList<Interval>();
        var seen = new HashSet<Long>();
        var repeated = new HashSet<Long>();
        try (var reader = Files.newBufferedReader(file)) {
            reader.readLine();
            for (String line; (line=reader.readLine())!=null;) {
                int row=hits.size()+1;
                Source s=parse(line,row,trait.equals(LDL));
                var point=new Interval(s.chrom,s.pos-1L,s.pos,s.id,"+");
                var hit=lift.map(point,0.95).target();
                hits.add(hit);
                if (hit!=null && primary(hit.chromosome())) {
                    long key=AouPrsVcf.locus(hit.chromosome(),Long.toString(hit.end()),row);
                    if (!seen.add(key)) repeated.add(key);
                }
            }
        }
        int unmapped=0, nonprimary=0, collisions=0, negative=0, indels=0, swaps=0, mismatches=0, exported=0;
        try (var reader=Files.newBufferedReader(file);
             var csv=CSVFormat.RFC4180.print(Files.newBufferedWriter(dir.resolve(trait+"_weights.csv")))) {
            csv.printRecord("variant_id","weight","contig","position","effect_allele","noneffect_allele");
            reader.readLine();
            for (int row=1;row<=hits.size();row++) {
                Source s=parse(reader.readLine(),row,trait.equals(LDL));
                var hit=hits.get(row-1);
                if (s.indel()) indels++;
                if (!s.effect.equals(s.column6)) swaps++;
                String status, base="NA", record="NA";
                if (hit!=null && hit.strand().equals("-")) negative++;
                if (hit==null) { unmapped++; status="UNMAPPED"; }
                else if (!primary(hit.chromosome())) { nonprimary++; status="NONPRIMARY"; }
                else if (repeated.contains(AouPrsVcf.locus(hit.chromosome(),Long.toString(hit.end()),row))) {
                    collisions++;
                    status="TARGET_COLLISION";
                } else if (hit.strand().equals("-") && (!flip || s.indel())) {
                    status=s.indel() ? "REVERSE_INDEL" : "NEGATIVE_EXCLUDED";
                } else if (s.indel() && !anchor) status="INDEL_EXCLUDED";
                else {
                    String ea=s.effect, other=s.other;
                    if (hit.strand().equals("-")) {
                        ea=complement(ea);
                        other=complement(other);
                    }
                    char ref=target.base(hit.chromosome(),hit.end());
                    base=Character.toString(ref);
                    if (s.indel() ? ea.charAt(0)!=ref || other.charAt(0)!=ref : ea.charAt(0)!=ref && other.charAt(0)!=ref) {
                        mismatches++;
                        status="REFERENCE_MISMATCH";
                    } else {
                        status=s.indel() ? "REVIEW_ANCHOR" : hit.strand().equals("-") ? "COMPLEMENTED" : "MATCH";
                        csv.printRecord(s.id,s.weight,hit.chromosome(),hit.end(),ea,other);
                        record=Integer.toString(++exported);
                    }
                }
                report.printRecord(trait,row,s.id,hit==null?"NA":hit.chromosome(),hit==null?"NA":hit.end(),
                        hit==null?"NA":hit.strand(),s.effect,s.column6,base,status,record);
            }
            if (reader.readLine()!=null) throw new IOException("Weights changed during conversion");
        }
        int n=hits.size();
        if (exported==0) throw new IOException("No eligible "+trait+" weights. Check chain, reference and policies");
        totals.printRecord(trait,n,unmapped,nonprimary,collisions,negative,indels,swaps,mismatches,exported,n-exported);
        if (swaps>0) warnings.add(trait+" has "+swaps+" rows where the A1 fields disagree. "
                +"Column 2 is the verified PGS000889 effect allele. Inspect both columns in mapping.tsv.");
        if (indels>0 && anchor) warnings.add(trait+" has "+indels+" indels. Verify every REVIEW_ANCHOR allele against "
                +"the normalized target VCF before scoring. Only the anchor was checked. Use --indels exclude to omit them.");
        if (exported<n) warnings.add(trait+" excluded "+(n-exported)+" of "+n+" weights. Check each missing weight_record "
                +"in mapping.tsv before accepting a partial model.");
    }
}
