/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Protein group audits, P230 iBAQ and P144 corrected TMT reporter intensities. */
final class ProteinGroupsCli {
    private ProteinGroupsCli() {}

    private static final String HELP = """
            protein-groups fdr --input proteinGroups.txt --out NEW
              [--fdr 0.01] [--plus-one no|yes] [--q-digits 5]
              Compute decoy/target rates and monotone q-values over complete score ties.
              Check reported Q-value ratios and keep passing forward, non-contaminant groups.
              Supply both classes and equal search space sizes. See docs/literature/protein-group-fdr.md.
              SKIP3 missing input. FAIL2 invalid flags, scores, headers or settings.

            protein-groups audit --format tsv|p014 --input FILE --out NEW
              Audit a proteinGroups.txt export (also .gz) or P014 Supplementary Table 15 (p014).
              Match Peptides, Sequence coverage and Intensity by sample. Keep all groups and zeros.
              Review groups.tsv, samples.tsv and WARNINGS.md. Licensed searches remain skipped.
              SKIP3. Restore missing input. FAIL2. Check headers, values or workbook version.
              See docs/literature/protein-groups-audit.md.

            protein-groups p230 --input mmc2.xlsx --out NEW
              Read the original P230 Table S4 (worksheet Table S3). Compare four groups with WT.
              See group-summary.tsv for replicate means and sample SDs on raw and log2 scales.
              The licensed MaxQuant search is skipped. See docs/literature/ibaq-sensitivity.md.

            protein-groups ibaq|tmt --input TABLE.tsv --design DESIGN.tsv [--id-column "Protein IDs"] --out NEW
              Design columns sample and group. Each sample names an exact input intensity column.
              ibaq   log2 positive values, >=2/3 observed in each group, per-sample MinDet q=0.01.
                     group-input.tsv shows all groups before filtering, including explicit zeros.
                     group-summary.tsv reports observed raw and log2 means and sample SDs,
                     plus log2 summaries after MinDet. Check imputed and unresolved counts.
                     Add --reference GROUP to compare pooled and Welch tests with and without fills.
                     Review contrasts.tsv and WARNINGS.md for decision changes and nominal P values.
              tmt    corrected intensities only. Filter identification flags and unique peptides,
                     then require all replicates in at least one group. No transformation or imputation.
              Both treat zero, blank and NA as missing. Review excluded.tsv and any WARNINGS.md.
              SKIP3. Restore missing inputs. FAIL2. Correct the table or design and use a new directory.
            """;

    private static final List<String> FLAGS = List.of("Reverse","Potential contaminant","Only identified by site");
    private static final String UNIQUE = "Unique peptides";
    record Protein(String id, double[] values) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String mode = args[0];
            if (mode.equals("fdr")) {
                var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                        Set.of("input","out","fdr","plus-one","q-digits"));
                return VariantScoreAnalysis.execute("protein-groups",mode,opts,out,err,
                        (dir,m,w) -> ProteinGroupFdr.run(input(opts,"input"),dir,opts,m,w));
            }
            if (mode.equals("audit")) {
                var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                        Set.of("input","out","format"));
                return VariantScoreAnalysis.execute("protein-groups",mode,opts,out,err,
                        (dir,m,w) -> ProteinGroupsAudit.run(input(opts,"input"),dir,opts,m,w));
            }
            var flags = switch (mode) {
                case "p230" -> Set.of("input","out");
                case "ibaq" -> Set.of("input","design","id-column","out","reference");
                case "tmt" -> Set.of("input","design","id-column","out");
                default -> throw new IllegalArgumentException("Choose audit, fdr, ibaq, p230 or tmt");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),flags);
            return VariantScoreAnalysis.execute("protein-groups",mode,opts,out,err,(dest,m,w) -> {
                boolean p230 = mode.equals("p230"), ibaq = mode.equals("ibaq") || p230;
                String reference = p230 ? "WT" : opts.get("reference");
                Pin data = input(opts,"input"), design;
                if (p230) {
                    IbaqSensitivity.extract(data,dest,m,w);
                    w.add("P230. KDM1A does not pass the two-thirds filter in every group. "
                            + "Compare recorded zeros and positive observations in group-input.tsv. "
                            + "Do not interpret a zero entry as confirmed protein absence.");
                    data = Pin.read(dest.resolve("p230.tsv"));
                    design = Pin.read(dest.resolve("design.tsv"));
                } else design = input(opts,"design");
                String id = opts.getOrDefault("id-column","Protein IDs");
                m.put("input_sha256",data.sha256());
                m.put("design_sha256",design.sha256());
                m.put("id_column",id);
                m.put("scale",ibaq ? "log2_iBAQ" : "corrected_reporter_intensity");
                if (ibaq) m.put("mindet_quantile",0.01);
                var samples = new ArrayList<String>();
                var groups = new LinkedHashMap<String,List<Integer>>();
                Set<String> reserved = new HashSet<>(List.of(id,"protein_id"));
                if (!ibaq) {
                    if (FLAGS.contains(id) || id.equals(UNIQUE)) throw new IOException("Check --id-column");
                    reserved.addAll(FLAGS);
                    reserved.add(UNIQUE);
                }
                try (var table = open(design.path(),"sample","group")) {
                    for (var row : table) {
                        String sample = field(row,"sample");
                        if (!reserved.add(sample)) throw new IOException("Repeated or reserved sample name "+sample);
                        groups.computeIfAbsent(field(row,"group"),g -> new ArrayList<>()).add(samples.size());
                        samples.add(sample);
                    }
                }
                if (samples.isEmpty()) throw new IOException("No samples in design");
                var required = new ArrayList<>(samples);
                required.add(id);
                if (!ibaq) {
                    required.addAll(FLAGS);
                    required.add(UNIQUE);
                }
                var ids = new HashSet<String>();
                var kept = new ArrayList<Protein>();
                var originals = new ArrayList<double[]>();
                try (var table = open(data.path(),required.toArray(String[]::new));
                     var inputSummary = ibaq ? IbaqGroupSummary.inputs(dest) : null;
                     var excluded = output(dest,"excluded.tsv","protein_id","reason")) {
                    for (var row : table) {
                        String protein = field(row,id);
                        if (!ids.add(protein)) throw new IOException("Duplicate protein ID at row "+row.getRecordNumber());
                        String reason = ibaq ? null : identificationFilter(row);
                        if (reason!=null) {
                            excluded.printRecord(protein,reason);
                            continue;
                        }
                        double[] values = new double[samples.size()];
                        double[] original = ibaq ? new double[values.length] : null;
                        for (int j=0; j<values.length; j++) {
                            String sample = samples.get(j), raw = row.get(sample);
                            double value = raw.isBlank() || raw.equals("NA") ? Double.NaN : number(raw,sample);
                            if (value<0) throw new IOException("Negative intensity for "+sample+" at row "+row.getRecordNumber());
                            if (ibaq) original[j] = value;
                            values[j] = value==0 ? Double.NaN : value;
                        }
                        boolean keep = eligible(values,groups.values(),ibaq);
                        if (ibaq) IbaqGroupSummary.beforeFilter(inputSummary,protein,original,groups,keep);
                        if (!keep) {
                            excluded.printRecord(protein,ibaq ? "below_two_thirds" : "no_complete_group");
                            continue;
                        }
                        if (ibaq) {
                            // Keep measured intensities for raw means and SDs without a log round trip.
                            originals.add(original);
                            for (int j=0; j<values.length; j++) values[j]=Math.log(values[j])/Math.log(2);
                        }
                        kept.add(new Protein(protein,values));
                    }
                }
                if (ids.isEmpty()) throw new IOException("No protein measurements");
                if (kept.isEmpty()) w.add("NO PROTEINS RETAINED. Inspect excluded.tsv, study groups and measurement scale.");
                // Capture the original observation mask before MinDet updates the matrix in place.
                var observed = new ArrayList<BitSet>();
                if (reference!=null)
                    for (Protein protein : kept) observed.add(IbaqSensitivity.observed(protein.values));
                long imputed=0;
                if (ibaq) {
                    try (var replacements = output(dest,"imputed.tsv","protein_id","sample","log2_value");
                         var thresholds = output(dest,"quantiles.tsv","sample","observed","q01")) {
                        double[] column = new double[kept.size()];
                        for (int j=0; j<samples.size(); j++) {
                            String sample = samples.get(j);
                            int count=0;
                            for (Protein protein : kept) {
                                double value = protein.values[j];
                                if (!Double.isNaN(value)) column[count++]=value;
                            }
                            if (count==0) {
                                if (reference!=null && !kept.isEmpty())
                                    throw new IOException("Cannot compute MinDet for "+sample+". Check the design and eligible intensities");
                                thresholds.printRecord(sample,0,"NA");
                                if (!kept.isEmpty()) w.add("No observed values for "+sample+
                                        ". MinDet left NA. Check sample assignment before downstream analysis.");
                                continue;
                            }
                            Arrays.sort(column,0,count);
                            // R quantile(type=7), on observed log2 values after the row filter.
                            double index = 1 + (count-1)*0.01;
                            int lower = (int)index-1;
                            double h = index - Math.floor(index);
                            double q = h==0 ? column[lower] : (1-h)*column[lower]+h*column[lower+1];
                            thresholds.printRecord(sample,count,q);
                            for (Protein protein : kept) {
                                if (Double.isNaN(protein.values[j])) {
                                    protein.values[j]=q;
                                    replacements.printRecord(protein.id,sample,q);
                                    imputed++;
                                }
                            }
                        }
                    }
                }
                var header = new ArrayList<>(samples);
                header.add(0,"protein_id");
                try (var matrix = output(dest,"matrix.tsv",header.toArray(String[]::new))) {
                    for (Protein protein : kept) {
                        Object[] row = new Object[header.size()];
                        row[0]=protein.id;
                        for (int j=0; j<protein.values.length; j++) {
                            double v = protein.values[j];
                            row[j+1] = Double.isNaN(v) ? "NA" : v;
                        }
                        matrix.printRecord(row);
                    }
                }
                m.put("samples",samples.size());
                m.put("groups",groups.size());
                m.put("protein_groups",ids.size());
                m.put("retained",kept.size());
                m.put("excluded",ids.size()-kept.size());
                m.put("imputed",imputed);
                if (ibaq) {
                    m.put("group_input_rows",(long) ids.size()*groups.size());
                    IbaqGroupSummary.write(dest,groups,kept,originals,m);
                }
                if (reference!=null) IbaqSensitivity.compare(dest,reference,groups,kept,observed,m,w);
                data.check();
                design.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See protein-groups --help.");
            return 2;
        }
    }

    private static String identificationFilter(CSVRecord row) throws IOException {
        for (String name : FLAGS) {
            String flag = row.get(name);
            if (flag.equals("+")) return name;
            if (!flag.isBlank()) throw new IOException("Expected blank or + for "+name+" at row "+row.getRecordNumber());
        }
        String count = field(row,UNIQUE);
        if (count.equals("0")) return UNIQUE;
        positive(count,UNIQUE);
        return null;
    }

    private static boolean eligible(double[] values, Collection<List<Integer>> groups, boolean ibaq) {
        for (var group : groups) {
            int observed = 0;
            for (int j : group) if (!Double.isNaN(values[j])) observed++;
            if (ibaq && 3L*observed < 2L*group.size()) return false;
            if (!ibaq && observed==group.size()) return true;
        }
        return ibaq;
    }
}
