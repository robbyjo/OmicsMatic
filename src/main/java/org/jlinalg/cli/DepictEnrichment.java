/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.zip.GZIPInputStream;

/** Checks prepared DEPICT loci and complete release 194 enrichment tables. */
final class DepictEnrichment {
    static final String BACKGROUND_SUFFIX = "_nperm500_kb500_rsq0.1_mhc25000000-35000000_colld0.5-collection-1000genomespilot-depict-150429";
    private static final String LOCI_HEADER = "snp_id\tchr\tlocus_start\tlocus_end\tgwas_pvalue\tnearest_gene\tgenes_in_locus";
    private static final List<String> FDR = List.of("<0.01", "<0.05", "<0.20", ">=0.20");
    private DepictEnrichment() {}

    static void require(boolean condition, String error) throws IOException {
        if (!condition) throw new IOException(error);
    }

    static int loci(Path path, boolean gzip) throws IOException {
        try (var raw = Files.newInputStream(path);
             var rows = new BufferedReader(new java.io.InputStreamReader(gzip ? new GZIPInputStream(raw) : raw, StandardCharsets.UTF_8))) {
            require(LOCI_HEADER.equals(rows.readLine()), "Expected the seven-column DEPICT prepared loci header in " + path);
            int count = 0;
            for (String line; (line = rows.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                require(fields.length == 7 && !fields[0].isBlank() && !fields[1].isBlank(), "Malformed locus in " + path);
                long start = Long.parseLong(fields[2].trim());
                long end = Long.parseLong(fields[3].trim());
                double probability = Double.parseDouble(fields[4].trim());
                require(start >= 0 && end >= start && probability >= 0 && probability <= 1, "Invalid locus coordinates or probability in " + path);
                count++;
            }
            require(count > 0, "Empty loci table: " + path);
            return count;
        }
    }

    static String filename(boolean tissues) {
        return tissues ? "enrichment_tissueenrichment.txt" : "enrichment_genesetenrichment.txt";
    }

    static Map<String,Object> audit(Path result, boolean tissues) throws IOException {
        int pCol = tissues ? 4 : 2;
        var header = new ArrayList<>(tissues ? List.of("MeSH term", "Name", "MeSH first level term", "MeSH second level term")
                                                 : List.of("Original gene set ID", "Original gene set description"));
        header.addAll(List.of("Nominal P value", "False discovery rate"));
        for (int i=1; i<=10; i++) header.add((tissues ? "Tissue-specific expression Z score gene " : "Reconstituted gene set Z score gene ") + i);
        Set<String> ids = new TreeSet<>();
        double previousP = -1;
        int previousBand = -1;
        try (var rows = Files.newBufferedReader(result)) {
            require(String.join("\t",header).equals(rows.readLine()), "Unexpected DEPICT enrichment header");
            for (String line; (line=rows.readLine()) != null;) {
                String[] fields=line.split("\t",-1);
                require(fields.length==header.size() && !fields[0].isEmpty() && ids.add(fields[0]), "Missing or duplicate enrichment identity");
                double p = Double.parseDouble(fields[pCol]);
                int band = FDR.indexOf(fields[pCol+1]);
                require(p >= previousP && p >= 0 && p <= 1 && band >= 0 && band >= previousBand, "Invalid probability, FDR band or result ordering for "+fields[0]);
                previousP=p;
                previousBand=band;
                for (int i=pCol+2; i<fields.length; i++) {
                    String gene=fields[i];
                    require(gene.equals("-") || gene.matches(".+ \\([-+]?[0-9]+\\.[0-9]+\\)"), "Invalid original top-gene score for "+fields[0]);
                }
            }
        }
        String expected=tissues ? "20c88595a0a8cd2df84b5a25711e8c5864e705adb91ba5d74e7c89ea516a3598"
                                : "c2a816c10302c0a2c9dbf66f389b53f58c3b7d842b5d90e11f9df3b27690f8fc";
        String hash=NextflowFiles.sha((String.join("\n",ids)+"\n").getBytes(StandardCharsets.UTF_8));
        require(ids.size()==(tissues?209:10968) && hash.equals(expected), "Original output does not cover the complete release 194 identifier set");
        return Map.of("rows",ids.size(),"axis_sha256",hash,"role",tissues?"tissue and cell enrichment":"gene-set enrichment");
    }

    static void checkWorker(Path stdout, Path stderr) throws IOException {
        Set<Integer> repetitions = new HashSet<>();
        boolean pool = false;
        try (var lines=Files.newBufferedReader(stdout)) {
            for (String line; (line=lines.readLine())!=null;) {
                require(!line.startsWith("Error") && !line.contains("Exception"),"Original worker reported an error: "+line);
                if (line.startsWith("Running repetition:\t"))
                    require(repetitions.add(Integer.parseInt(line.substring(line.indexOf('\t')+1).trim())),"Duplicate original repetition");
                if (line.startsWith("Total number of permuted loci in all available permutation files:\t"))
                    pool=Long.parseLong(line.substring(line.indexOf('\t')+1).trim())>0;
            }
        }
        require(pool && repetitions.size()==50 && repetitions.containsAll(java.util.stream.IntStream.rangeClosed(1,50).boxed().toList()),
                "Incomplete original permutation pool or FDR repetitions");
        require(Files.size(stderr)==0, "Original worker wrote diagnostic output. Inspect stderr.txt before interpreting results.");
    }
}
