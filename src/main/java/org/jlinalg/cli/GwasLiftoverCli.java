/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human summary-statistic build changes in R040 and R042. */
final class GwasLiftoverCli {
    private GwasLiftoverCli() {}
    private static final String HELP = """
            gwas-liftover array-vcf --input ARRAY.vcf_OR_DIRECTORY --chain SOURCE_TO_TARGET --target TARGET.fa --out NEW
              Native CrossMap 0.2.7 VCF rules for R047. Supply a plain target FASTA and adjacent .fai.
              Use PLINK GT records. Review records.tsv and WARNINGS.md before sorting or comparing genotypes.
              Reference alleles can change while ALT and GT stay fixed, even on the reverse strand.
            gwas-liftover points --input POINTS.tsv --chain SOURCE_TO_TARGET --out NEW
              Columns id chrom pos [strand]. Preserves all mappings including repeats.
            gwas-liftover alleles --input SNVS.tsv --target TARGET.fa [--chain SOURCE_TO_TARGET] --out NEW
              Add ref alt [beta] [eaf] to point columns. Effects and frequencies must refer to ALT.
              With no chain, points must already be in target coordinates. An adjacent .fai is required.
              Both point commands default to --base 1. Use --base 0 for zero-based input and output.
            gwas-liftover bcftools --bcftools EXE --input GWAS.vcf --chain FILE --source A.fa --target B.fa --out NEW
            gwas-liftover transanno-vcf --transanno EXE --input DATA.vcf --chain FILE --source A.fa --target B.fa --out NEW
            gwas-liftover transanno-genes --transanno EXE --format gtf|gff3 --input DATA --chain FILE --out NEW
              Providers need indexed assembly FASTAs for VCF. Set --timeout in seconds (default 3600).
              Check rejected records and effect tags before pooling statistics. Output is unsorted.
              SKIP3. Restore inputs, indexes or required provider. FAIL2. Fix data or command settings.
              Retry with a fresh output directory. See docs/literature/gwas-liftover.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> allowed = switch (op) {
                case "array-vcf" -> Set.of("input","chain","target","out");
                case "points" -> Set.of("input","chain","base","out");
                case "alleles" -> Set.of("input","chain","target","base","out");
                case "bcftools","transanno-vcf" -> Set.of("input","chain","source","target","timeout","out",
                        op.equals("bcftools") ? "bcftools" : "transanno");
                case "transanno-genes" -> Set.of("input","chain","transanno","timeout","format","out");
                default -> throw new IllegalArgumentException("Unknown gwas-liftover operation");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("gwas-liftover",op,options,out,err,(dir,m,w)-> {
                if (op.equals("array-vcf")) {
                    ArrayLift.run(options,dir,m,w);
                    return;
                }
                var inputs = new LinkedHashMap<String,Pin>();
                inputs.put("input",input(options,"input"));
                if (!op.equals("alleles") || options.containsKey("chain")) inputs.put("chain",input(options,"chain"));
                for (String key : List.of("source","target")) if (allowed.contains(key)) {
                    var fasta = input(options,key);
                    inputs.put(key,fasta);
                    inputs.put(key+"_index",Pin.read(Path.of(fasta.path()+".fai")));
                }
                for (var e : inputs.entrySet()) m.put(e.getKey()+"_sha256",e.getValue().sha256());
                if (op.equals("points") || op.equals("alleles")) {
                    int base = FollowupSupport.integer(options,"base",1,0,1);
                    m.put("base",base);
                    points(inputs,base,dir,m,w);
                } else GwasLiftoverProvider.run(op,options,inputs,dir,m,w);
                for (var pin : inputs.values()) pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gwas-liftover --help.");
            return 2;
        }
    }

    private static void points(Map<String,Pin> inputs, int base, Path dir, Map<String,Object> m,
                               List<String> warnings) throws Exception {
        var index = inputs.containsKey("chain") ? new GwasLiftoverIndex(inputs.get("chain").path()) : null;
        if (index != null) {
            m.put("chains",index.summary.chains());
            m.put("blocks",index.summary.blocks());
        }
        boolean check = inputs.containsKey("target");
        var counts = new TreeMap<String,Long>();
        long records = 0, eligible = 0, hits = 0;
        try (var fasta = check ? new IndexedFastaSequenceFile(inputs.get("target").path()) : null;
             var t = open(inputs.get("input").path(),"id","chrom","pos");
             var status = output(dir,"status.tsv","row","id","source_chrom","source_pos","strand","hits","status");
             var targets = output(dir,"mappings.tsv","row","id","rank","chrom","pos","strand","score","chain_id");
             var harmonized = check ? output(dir,"alleles.tsv","row","id","chrom","pos","ref","alt","beta","eaf","action") : null) {
            if (check && !t.getHeaderNames().containsAll(List.of("ref","alt")))
                throw new IOException("Allele correction requires ref and alt columns");
            for (var r : t) {
                records++;
                String id = field(r,"id"), chrom = field(r,"chrom");
                String strand = r.isMapped("strand") ? field(r,"strand") : "+";
                if (!strand.equals("+") && !strand.equals("-")) throw new IOException("Expected + or - strand at row " + records);
                long position = Long.parseLong(field(r,"pos"));
                if (position < base || position == Long.MAX_VALUE) throw new IOException("Position outside base convention at row " + records);
                long zero = position - base;
                var mapped = index == null ? List.of(new GwasLiftoverIndex.Hit(chrom,zero,strand,0,0))
                                           : index.lookup(chrom,zero,strand);
                int rank = 0;
                for (var hit : mapped) {
                    targets.printRecord(records,id,++rank,hit.chrom(),Math.addExact(hit.position(),base),hit.strand(),
                            index == null ? "" : hit.score(),index == null ? "" : hit.chain());
                    hits++;
                }
                String result;
                if (mapped.isEmpty()) result = index.known(chrom) ? "unmapped" : "unknown-contig";
                else if (mapped.size() > 1) result = "ambiguous";
                else if (check) {
                    var hit = mapped.get(0);
                    if (index != null && fasta.getIndex().hasIndexEntry(hit.chrom())
                            && fasta.getIndex().getIndexEntry(hit.chrom()).getSize() != index.summary.toLengths().get(hit.chrom()))
                        throw new IOException("Target FASTA and chain disagree on length of " + hit.chrom());
                    result = harmonize(fasta,r,hit,base,harmonized);
                    if (result.startsWith("keep") || result.startsWith("swap")) eligible++;
                } else {
                    eligible++;
                    result = "unique";
                }
                status.printRecord(records,id,chrom,position,strand,mapped.size(),result);
                counts.merge(result,1L,Long::sum);
            }
        }
        if (records == 0) throw new IOException("Supply one or more points");
        m.put("records",records);
        m.put("mapping_rows",hits);
        m.put("eligible",eligible);
        m.put("outcomes",counts);
        if (eligible != records) warnings.add("WARNING. " + (records-eligible) + " of " + records
                + " rows lack a single usable result. Check status.tsv before analysis. All candidate positions remain in mappings.tsv.");
        if (check) warnings.add("WARNING. Use alleles.tsv for eligible SNVs only. Verify ALT coding for beta and eaf. Do not merge by row order alone.");
    }

    private static String harmonize(IndexedFastaSequenceFile fasta, CSVRecord row, GwasLiftoverIndex.Hit hit,
                                    int base, VariantScoreAnalysis.TableWriter out) throws IOException {
        String ref = field(row,"ref").toUpperCase(Locale.ROOT);
        String alt = field(row,"alt").toUpperCase(Locale.ROOT);
        if (!ref.matches("[ACGT]") || !alt.matches("[ACGT]") || ref.equals(alt)) return "unsupported-alleles";
        if (!fasta.getIndex().hasIndexEntry(hit.chrom())) return "absent-reference-contig";
        if (hit.position() >= fasta.getIndex().getIndexEntry(hit.chrom()).getSize()) return "outside-reference";
        long pos1 = hit.position()+1;
        String actual = fasta.getSubsequenceAt(hit.chrom(),pos1,pos1).getBaseString().toUpperCase(Locale.ROOT);
        if (!actual.matches("[ACGT]")) return "ambiguous-reference";
        boolean reverse = hit.strand().equals("-");
        if (reverse) {
            ref = complement(ref);
            alt = complement(alt);
        }
        boolean swap = alt.equals(actual);
        if (!swap && !ref.equals(actual)) return "reference-mismatch";
        String action = (swap ? "swap" : "keep") + (reverse ? "-complement" : "");
        Double beta = row.isMapped("beta") ? number(field(row,"beta"),"ALT beta") : null;
        Double eaf = row.isMapped("eaf") ? number(field(row,"eaf"),"ALT frequency") : null;
        if (eaf != null && (eaf < 0 || eaf > 1)) throw new IOException("Expected ALT frequency in [0,1] at row " + row.getRecordNumber());
        out.printRecord(row.getRecordNumber(),field(row,"id"),hit.chrom(),hit.position()+base,actual,swap ? ref : alt,
                beta == null ? "" : swap ? -beta : beta,eaf == null ? "" : swap ? 1-eaf : eaf,action);
        return action;
    }

    private static String complement(String allele) {
        return String.valueOf("TGCA".charAt("ACGT".indexOf(allele)));
    }
}
