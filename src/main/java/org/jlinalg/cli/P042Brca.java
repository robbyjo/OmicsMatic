/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Count the published, selected P042 germline BRCA entries and their reported subtypes. */
final class P042Brca {
    private P042Brca() {}

    static final String HELP = """
            p042-somatic-qc brca --workbook 41586_2025_9812_MOESM3_ESM.xlsx --out NEW
            Audit published germline BRCA entries in ST2 joined to ST12 by ID.
            Checks the reported HRD scores against > 0.20. No CancerVision execution.
            Protect rows.tsv. Inspect summary.tsv, cross.tsv and WARNINGS.md.
            SKIP3. Supply the original workbook. FAIL2. Check its SHA-256 and layout.
            """;
    private static final String SHA256 = "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888";
    private static final BigDecimal CUTOFF = new BigDecimal("0.20");
    private static final List<String> HEADER = List.of("ID","CHROM","POS","REF","ALT","SYMBOL",
            "HGVSc","HGVSp","Consequence","Clinvar","HRD score");
    private static final List<String> FIELDS = List.of("gene","consequence","clinvar","pam50","intclust");
    private record Subtype(String pam, String ic) {}
    private record Allele(String chrom, String pos, String ref, String alt) {}
    private record Observation(String id, Allele allele) {}
    private record Annotation(String gene, String coding, String protein, String consequence, String clinvar) {}
    private record Row(int source, String id, Allele allele, Annotation annotation, BigDecimal score, Subtype subtype) {
        List<String> levels() {
            return List.of(annotation.gene, annotation.consequence, annotation.clinvar, subtype.pam, subtype.ic);
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("workbook","out"));
            return VariantScoreAnalysis.execute("p042-somatic-qc", "brca",
                    Map.of("out",FollowupSupport.required(opts,"out")), out, err, (dir,meta,warnings) -> {
                if (opts.getOrDefault("workbook","").isBlank())
                    throw new VariantScoreAnalysis.Unavailable("Supply --workbook with the original P042 supplement");
                var pin = AnalysisFileSupport.input(opts,"workbook");
                if (!SHA256.equals(pin.sha256()))
                    throw new IOException("SHA-256 mismatch. Restore the original 41586_2025_9812_MOESM3_ESM.xlsx");
                var audit = new Audit();
                try (var book = new DeepRipeWorkbook(pin.path())) {
                    book.rows("ST12",audit::clinical);
                    book.rows("ST2",audit::variants);
                }
                pin.check();
                audit.requireComplete();
                audit.write(dir);
                meta.put("study","P042, DOI 10.1038/s41586-025-09812-3, ST2 and ST12");
                meta.put("published_workbook_sha256",pin.sha256());
                meta.put("input_sha256",Map.of("workbook",pin.sha256()));
                meta.put("hrd_check","reported score > 0.20");
                meta.put("clinical_ids",audit.subtypes.size());
                meta.put("selected_rows",audit.rows.size());
                meta.put("selected_ids",audit.scores.size());
                meta.put("distinct_alleles",audit.annotations.size());
                warnings.add("WARNING. ST2 is a selected germline subset. The authors report BRCA loss of "
                        + "heterozygosity (LOH) and no additional HRD-gene mutations. The workbook lacks "
                        + "the underlying LOH evidence. The counts cannot establish prevalence.");
                warnings.add("WARNING. These are supplied HRD scores and ClinVar labels. No CancerVision "
                        + "execution, HRD estimation, reclassification, clinical inference or treatment advice. "
                        + "Preserve blank annotations separately from Unknown and NA. IDs and alleles can "
                        + "occur in multiple groups. Keep rows.tsv and small strata private.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check p042-somatic-qc brca --help.");
            return 2;
        }
    }

    static final class Audit {
        private final Map<String,Subtype> subtypes = new HashMap<>();
        private final Map<String,BigDecimal> scores = new HashMap<>();
        private final Map<Allele,Annotation> annotations = new HashMap<>();
        private final Set<Observation> observations = new HashSet<>();
        private final List<Row> rows = new ArrayList<>();
        private boolean clinicalHeader, variantHeader;

        void clinical(int n, List<String> f) throws IOException {
            if (n < 4 || n > 1368) return; // Exclude titles and footnotes.
            if (f.size() < 17) throw new IOException("Incomplete ST12 row " + n);
            String id = f.get(0), pam = f.get(15), ic = f.get(16);
            if (n == 4) {
                if (clinicalHeader || !id.equals("ID") || !pam.equals("PAM50") || !ic.equals("IntClust"))
                    throw new IOException("Check the ST12 header in A, P and Q");
                clinicalHeader = true;
                return;
            }
            if (!clinicalHeader || n != subtypes.size()+5 || !id.matches("[1-9][0-9]{0,3}")
                    || Integer.parseInt(id) > 1364 || subtypes.containsKey(id))
                throw new IOException("Check ST12 row order and unique IDs at row " + n);
            if (!Set.of("LumA","LumB","Her2","Basal","Normal","NA").contains(pam)
                    || !ic.matches("[1-9]|10|NA") || pam.equals("NA") != ic.equals("NA"))
                throw new IOException("Unexpected or unpaired ST12 subtype at row " + n);
            subtypes.put(id,new Subtype(pam,ic));
        }

        void variants(int n, List<String> f) throws IOException {
            if (n < 3) return;
            if (n == 3) {
                if (variantHeader || !HEADER.equals(f)) throw new IOException("Check the ST2 header in A through K");
                variantHeader = true;
                return;
            }
            if (!variantHeader || n != rows.size()+4 || n > 91 || f.size() != HEADER.size())
                throw new IOException("Incomplete or unexpected ST2 row " + n);
            for (int i=0; i<f.size(); i++) {
                String s = f.get(i);
                if ((s.isEmpty() && i != 7 && i != 9) || !s.equals(s.strip())
                        || s.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Check ST2 " + HEADER.get(i) + " at row " + n);
            }
            String id = f.get(0);
            Subtype subtype = subtypes.get(id);
            if (subtype == null) throw new IOException("Missing ST12 match for ST2 row " + n);
            var allele = new Allele(f.get(1),f.get(2),f.get(3),f.get(4));
            var annotation = new Annotation(f.get(5),f.get(6),f.get(7),f.get(8),f.get(9));
            if (!(annotation.gene.equals("BRCA1") && allele.chrom.equals("chr17")
                    || annotation.gene.equals("BRCA2") && allele.chrom.equals("chr13"))
                    || !allele.pos.matches("[1-9][0-9]{0,8}") || !allele.ref.matches("[ACGT]+")
                    || !allele.alt.matches("[ACGT]+") || allele.ref.equals(allele.alt))
                throw new IOException("Check gene, chromosome, position and alleles at ST2 row " + n);
            BigDecimal score;
            try {
                score = P042SomaticQcCli.decimal(f.get(10),"HRD score");
            } catch (IllegalArgumentException invalid) {
                throw new IOException("Invalid HRD score at ST2 row " + n);
            }
            if (score == null || score.compareTo(CUTOFF) <= 0 || score.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("Expected 0.20 < HRD score <= 1 at ST2 row " + n);
            if (scores.containsKey(id) && scores.get(id).compareTo(score) != 0)
                throw new IOException("Inconsistent HRD score for a repeated ID at ST2 row " + n);
            if (annotations.containsKey(allele) && !annotations.get(allele).equals(annotation))
                throw new IOException("Conflicting annotation for a repeated allele at ST2 row " + n);
            if (!observations.add(new Observation(id,allele)))
                throw new IOException("Duplicate ID and allele at ST2 row " + n);
            scores.put(id,score);
            annotations.put(allele,annotation);
            rows.add(new Row(n,id,allele,annotation,score,subtype));
        }

        void requireComplete() throws IOException {
            if (subtypes.size() != 1364 || rows.size() != 88)
                throw new IOException("Expected 1,364 ST12 samples and 88 ST2 entries");
        }

        void write(Path dir) throws IOException {
            if (rows.isEmpty()) throw new IOException("No selected ST2 rows");
            try (var detail = output(dir,"rows.tsv","source_row","id","chrom","pos","ref","alt","gene",
                         "hgvsc","hgvsp","consequence","clinvar","hrd_score","pam50","intclust");
                 var summary = output(dir,"summary.tsv","field","value","rows","ids","alleles");
                 var cross = output(dir,"cross.tsv","field_a","value_a","field_b","value_b","rows","ids","alleles")) {
                for (Row r : rows) {
                    Allele a = r.allele;
                    Annotation x = r.annotation;
                    detail.printRecord(r.source,r.id,a.chrom,a.pos,a.ref,a.alt,x.gene,x.coding,x.protein,
                            x.consequence,x.clinvar,r.score,r.subtype.pam,r.subtype.ic);
                }
                summary.printRecord("all","all",rows.size(),scores.size(),annotations.size());
                for (int i=0; i<FIELDS.size(); i++) {
                    for (int j=i; j<FIELDS.size(); j++) {
                        var counts = new LinkedHashMap<Levels,Counts>();
                        for (Row r : rows) {
                            var levels = r.levels();
                            var pair = new Levels(levels.get(i),levels.get(j));
                            counts.computeIfAbsent(pair,k -> new Counts()).add(r);
                        }
                        for (var e : counts.entrySet()) {
                            var key = e.getKey();
                            Counts c = e.getValue();
                            if (i == j) summary.printRecord(FIELDS.get(i),key.a,c.rows,c.ids.size(),c.alleles.size());
                            else cross.printRecord(FIELDS.get(i),key.a,FIELDS.get(j),key.b,
                                    c.rows,c.ids.size(),c.alleles.size());
                        }
                    }
                }
            }
        }
    }

    private record Levels(String a, String b) {}
    private static final class Counts {
        private int rows;
        private final Set<String> ids = new HashSet<>();
        private final Set<Allele> alleles = new HashSet<>();

        void add(Row r) {
            rows++;
            ids.add(r.id);
            alleles.add(r.allele);
        }
    }
}
