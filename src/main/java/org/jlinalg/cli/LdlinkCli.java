/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Offline LDlink pair/matrix estimates on explicitly supplied phased human reference data. */
final class LdlinkCli {
    private LdlinkCli() {}
    static final String SOURCE = "7ad5257acb1026cb62c3322b824de849a63153e3";
    private static final Pattern QUERY = Pattern.compile("rs[0-9]+|chr(?:[1-9]|1[0-9]|2[0-2]|X|Y):[1-9][0-9]*");
    private static final Pattern BASES = Pattern.compile("[ACGTN]+");
    private static final String HELP = """
            ldlink pair|matrix --vcf PHASED.vcf[.gz] --panel IGSR.panel --pop CEU --genome-build grch37
                               --variants IDS.txt --out NEW_DIRECTORY
            pair calculates haplotype counts, allele frequencies, |D'|, r², chi-square and significance for two variants.
            matrix writes r2.tsv and dprime.tsv for one chromosome, ordered by genomic position as in NCI LDmatrix.
            List one exact rsID or chr:position per line. Supply jointly phased biallelic reference genotypes.
            Build choices are grch37, grch38 and grch38_high_coverage. Select a population, superpopulation, union (CEU+FIN), or ALL.
            Local computation uses your supplied reference. Skipped runs (exit 3) and errors (exit 2) have actionable WARNINGS.md.
            ldlink plot           Render an LDmatrix as a labeled SVG. See ldlink plot --help.
            ldlink pair-service   Query the official NCI LDpair endpoint with a pairs file and your LDLINK_TOKEN.
            ldlink matrix-service Query the official NCI LDmatrix endpoint with a variants file and your LDLINK_TOKEN.
            See --help after either service command. Service requests use only the variants, population and selected build.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP);
            return 0;
        }
        if (args[0].equals("plot")) return LdlinkPlot.run(args, out, err);
        if (args[0].equals("pair-service") || args[0].equals("matrix-service")) {
            return LdlinkService.run(args, out, err);
        }
        boolean pair = args[0].equals("pair");
        if (!pair && !args[0].equals("matrix")) {
            err.println("FAIL2. Unknown operation. See ldlink --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("vcf","panel","pop","genome-build","variants","out"));
            return VariantScoreAnalysis.execute("LDlink",args[0],opts,out,err,
                    (dir,manifest,warnings)->analyze(pair,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See ldlink --help.");
            return 2;
        }
    }

    record Entry(String query, String id, LdlinkrProxyVcf.Site site) {
        LdlinkrProxyVcf.Marker marker() { return site.variant(); }
    }

    private static void analyze(boolean pair, Map<String,String> o, Path output,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path vcf = Path.of(FollowupSupport.required(o,"vcf"));
        Path panel = Path.of(FollowupSupport.required(o,"panel"));
        Path list = Path.of(FollowupSupport.required(o,"variants"));
        String population = FollowupSupport.required(o,"pop");
        String build = FollowupSupport.required(o,"genome-build");
        if (!Set.of("grch37","grch38","grch38_high_coverage").contains(build))
            throw new IOException("Supply grch37, grch38 or grch38_high_coverage for the assembly of the input VCF");
        List<String> queries = Files.readAllLines(list).stream().map(String::strip).filter(s->!s.isEmpty()).toList();
        if (pair ? queries.size()!=2 : queries.isEmpty() || queries.size()>3000)
            throw new IOException(pair ? "Provide exactly two input variant IDs" : "Provide 1 to 3000 input variants");
        for (String q:queries) if (!QUERY.matcher(q).matches())
            throw new IOException("Invalid query "+q+". Use a literal rsID or chrN:position");
        if (!pair && new HashSet<>(queries).size()!=queries.size())
            throw new IOException("Supply distinct query IDs for the matrix");
        Set<String> needed = new HashSet<>(queries);
        Map<String,Entry> matched = new HashMap<>();
        Map<String,String> excluded = new LinkedHashMap<>();
        var operation = pair ? LdlinkrProxyVcf.Operation.PAIR : LdlinkrProxyVcf.Operation.MATRIX;
        try (var input = new LdlinkrProxyVcf(vcf,panel,population,build)) {
            manifest.put("selected_samples",input.selected.length);
            LdlinkrProxyVcf.Marker m;
            while ((m=input.next())!=null) {
                List<String> ids = new ArrayList<>(Arrays.asList(m.id().split(";")));
                ids.add(m.coordinate());
                ids.removeIf(id->!needed.contains(id));
                if (ids.isEmpty()) continue;
                boolean supported = BASES.matcher(m.ref()).matches() && BASES.matcher(m.alt()).matches()
                        && !m.ref().equals(m.alt()) && !m.label(false).equals(m.label(true))
                        && (!m.chromosome().equals("Y") || build.equals("grch37"));
                LdlinkrProxyVcf.Site site = supported ? input.decode(m,operation) : null;
                for (String q:ids) {
                    if (matched.containsKey(q) || excluded.containsKey(q))
                        throw new IOException("Ambiguous reference query "+q+". Supply a unique assembly-matched VCF record");
                    if (!supported) {
                        excluded.put(q,"unsupported allele or GRCh38 chromosome Y");
                        continue;
                    }
                    String id = q.startsWith("rs") ? q : Arrays.stream(m.id().split(";"))
                            .filter(alias->alias.matches("rs[0-9]+")).findFirst().orElse(q);
                    matched.put(q,new Entry(q,id,site));
                }
            }
            if (input.referenceCallsExcluded>0) warnings.add("LDmatrix excluded both chromosome copies from "
                    +input.referenceCallsExcluded+" unphased, partial or unsupported GT calls at requested markers. Use a jointly phased reference.");
        }
        for (String q:needed) if (!matched.containsKey(q)) excluded.putIfAbsent(q,"absent from the supplied VCF");
        if (!excluded.isEmpty()) {
            String message="Unresolved variants "+excluded+". Verify rsIDs, alleles, genome build and reference coverage";
            if (pair || matched.isEmpty()) throw new VariantScoreAnalysis.Unavailable(message);
            warnings.add(message);
        }
        List<Entry> entries = new ArrayList<>();
        for (String q:queries) if (matched.containsKey(q)) entries.add(matched.get(q));
        manifest.put("original_source_commit",SOURCE);
        manifest.put("population",population);
        manifest.put("genome_build",build);
        manifest.put("requested",queries);
        manifest.put("panel_sha256",FollowupSupport.hash(panel));
        manifest.put("vcf_sha256",FollowupSupport.hash(vcf));
        manifest.put("variants_sha256",FollowupSupport.hash(list));
        if (pair) {
            var a=entries.get(0);var b=entries.get(1);
            if (!a.marker().chromosome().equals(b.marker().chromosome())) warnings.add("The variants are on different chromosomes. LDpair counts input copy labels; their alignment across chromosomes has no established phase.");
            LdlinkTables.pair(output,a,b,warnings);
        } else {
            if (entries.stream().map(e->e.marker().chromosome()).distinct().count()!=1)
                throw new IOException("For LDmatrix, select one chromosome per run");
            entries.sort(Comparator.comparingInt(e->e.marker().position()));
            if (entries.stream().map(e->e.marker().position()).distinct().count()!=entries.size())
                throw new IOException("Matrix query aliases share a coordinate. Resolve one biallelic record per position");
            if ((long)entries.get(entries.size()-1).marker().position()-entries.get(0).marker().position()>1000000)
                warnings.add("The selected interval exceeds 1 Mb. Review long-range phasing before interpreting its LD pattern.");
            LdlinkTables.matrix(output,entries,warnings);
        }
        try (var f=VariantScoreAnalysis.output(output,"markers.tsv","query","variant","coordinate","vcf_ref","vcf_alt","display_ref","display_alt")) {
            for (var e:entries) {
                var m=e.marker();
                f.printRecord(e.query(),e.id(),m.coordinate(),m.ref(),m.alt(),m.label(false),m.label(true));
            }
        }
    }
}
