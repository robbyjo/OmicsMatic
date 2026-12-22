/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Summarize existing SuSiE sets by panel and lead frequency (R038, Extended Data Fig. 6). */
final class SusieResolution {
    private SusieResolution() {}

    static final String HELP = """
            susie-tools resolution --input TABLE.tsv[.gz] --out NEW
              Supply Set, trait, loci, Component, CS_SNP, PIP and maf_loci. Use chromosome:position:ref:alt
              for loci and CS_SNP. Enter literal NA in Component, CS_SNP and PIP together for no set.
              Use marginal member PIPs. Each (Set,trait,loci,Component) identifies one credible set.
              Leads below/above MAF 0.01 are Rare/Common. Exact 0.01 leads are kept separately as Boundary.
              Inspect sets.tsv, summary.tsv, distribution.tsv, quantiles.tsv and WARNINGS.md.
              No-set loci remain separate from singletons. Check fit eligibility and common coverage.
              SKIP3 restore a missing file. FAIL2 correct invalid inputs and retry in a fresh directory.
              See docs/literature/susie-resolution.md for the published panel comparison.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && Set.of("--help","-h").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var flags = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            var options = FollowupSupport.options(flags, Set.of("input","out"));
            return VariantScoreAnalysis.execute("susie-tools","resolution",options,out,err,
                    (dir,manifest,warnings) -> analyze(options,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See susie-tools resolution --help.");
            return 2;
        }
    }

    private static String id(CSVRecord r,String name) throws IOException {
        String x = field(r,name);
        if (x.equals("NA") || !x.equals(x.strip()) || x.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid " + name + " at record " + r.getRecordNumber());
        return x;
    }

    private static int position(String variant,String chromosome,long row) throws IOException {
        String[] s = variant.split(":",-1);
        if (s.length!=4 || s[0].isBlank() || s[2].isBlank() || s[3].isBlank()
                || (chromosome!=null && !chromosome.equals(s[0])))
            throw new IOException("Check variant and locus chromosomes and allele fields at record " + row);
        return positive(s[1],"position at record " + row);
    }

    private static BigDecimal probability(CSVRecord r,String key,double limit) throws IOException {
        String value = field(r,key);
        try {
            var exact = new BigDecimal(value);
            double x = exact.doubleValue();
            if (exact.signum()>=0 && exact.compareTo(BigDecimal.valueOf(limit))<=0
                    && (x!=0 || exact.signum()==0)) return exact;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Check " + key + " in [0," + limit + "] at record " + r.getRecordNumber());
    }

    private static void analyze(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Pin pin = input(options,"input");
        var table = new ResolutionTable();
        int rows = 0;
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setHeader().setSkipHeaderRecord(true)
                .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get();
        try (var reader = FollowupSupport.textReader(pin.path()); var data = format.parse(reader)) {
            var header = data.getHeaderNames();
            if (!header.containsAll(List.of("Set","trait","loci","Component","CS_SNP","PIP","maf_loci")))
                throw new IOException("Missing resolution columns. See susie-tools resolution --help");
            for (CSVRecord row : data) {
                long i = row.getRecordNumber();
                String panel = id(row,"Set"), trait = id(row,"trait"), lead = id(row,"loci");
                position(lead,null,i);
                BigDecimal maf = probability(row,"maf_loci",.5);
                String group = ResolutionTable.stratum(maf);
                if (row.isMapped("variant_loci") && !field(row,"variant_loci").equals(group))
                    throw new IOException("variant_loci disagrees with maf_loci at record " + i);
                boolean absent = field(row,"Component").equals("NA");
                if (absent != field(row,"CS_SNP").equals("NA") || absent != field(row,"PIP").equals("NA"))
                    throw new IOException("Supply all three NA fields for an absent set at record " + i);
                var locus = table.locus(panel,trait,lead,maf,group,absent,i);
                if (!absent) {
                    String snp = id(row,"CS_SNP");
                    int bp = position(snp,lead.substring(0,lead.indexOf(':')),i);
                    locus.add(id(row,"Component"),snp,bp,probability(row,"PIP",1).doubleValue(),i);
                }
                rows++;
            }
        }
        if (rows==0) throw new IOException("Supply at least one locus");
        pin.check();
        manifest.put("input_sha256",pin.sha256());
        manifest.put("records",rows);
        table.write(dir,manifest,warnings);
    }
}
