/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Checks the positional invariants assumed by the original native loader. */
record PescaLoci(Map<String,List<Path>> rosters, int regions, int sites) {
    private static final Pattern WHITE = Pattern.compile("\\s+");
    private static final String POST_HEADER = "SNP\tBP\tA0_GWAS1\tA1_GWAS1\tZ_GWAS1\tA0_GWAS2\tA1_GWAS2\tZ_GWAS2\tP_GWAS1_ONLY\tP_GWAS2_ONLY\tP_BOTH";
    private static final String FIT_HEADER = "iter\tnsnp\tq00\tq01\tq10\tq11\tf00\tf01\tf10\tf11";

    static PescaLoci load(Map<String,String> options) throws Exception {
        var rosters = new LinkedHashMap<String,List<Path>>();
        int regions = -1;
        for (String key : PescaCli.LISTS) {
            Path list = readable(Path.of(FollowupSupport.required(options,key)));
            List<Path> entries = new ArrayList<>();
            try (var reader = Files.newBufferedReader(list)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (line.isBlank()) throw new IOException("Blank locus path in "+list);
                    entries.add(readable(list.getParent().resolve(line)));
                }
            }
            if (entries.isEmpty()) throw new IOException("Empty locus roster "+list);
            if (regions >= 0 && regions != entries.size()) throw new IOException("All four rosters must list the same number of loci");
            regions = entries.size();
            rosters.put(key,entries);
        }
        int sites = 0;
        var seen = new HashSet<String>();
        for (int i = 0; i < regions; i++) {
            Path a = rosters.get("zscore1").get(i);
            Path b = rosters.get("zscore2").get(i);
            int n = 0;
            try (var left = Files.newBufferedReader(a); var right = Files.newBufferedReader(b)) {
                if (left.readLine() == null || right.readLine() == null) throw new IOException("Expected a header in both GWAS files");
                for (String first; (first = left.readLine()) != null;) {
                    String second = right.readLine();
                    if (second == null) throw new IOException("Population variant counts differ at locus "+(i+1));
                    String[] x = zscore(first,a);
                    String[] y = zscore(second,b);
                    if (!x[0].equals(y[0]) || Long.parseLong(x[1]) != Long.parseLong(y[1])) throw new IOException("GWAS SNP/BP order differs at "+x[0]);
                    if (!seen.add(x[0])) throw new IOException("Repeated marker ID "+x[0]+". Use non-overlapping locus rosters");
                    n++;
                }
                if (right.readLine() != null) throw new IOException("Population variant counts differ at locus "+(i+1));
            }
            if (n == 0) throw new IOException("No variant rows at locus "+(i+1));
            checkMatrix(rosters.get("ld1").get(i),n);
            checkMatrix(rosters.get("ld2").get(i),n);
            sites = Math.addExact(sites,n);
        }
        if (sites > Integer.parseInt(options.get("totnsnp"))) throw new IOException("--totnsnp must include all submitted loci");
        return new PescaLoci(rosters,regions,sites);
    }

    private static Path readable(Path value) throws IOException {
        Path result = value.toAbsolutePath().normalize();
        if (!Files.isRegularFile(result) || !Files.isReadable(result)) throw new VariantScoreAnalysis.Unavailable("Restore the readable input "+result);
        return result;
    }

    private static String[] zscore(String line, Path file) throws IOException {
        String[] x = WHITE.split(line.strip());
        if (x.length < 5 || x[2].length() != 1 || x[3].length() != 1) throw new IOException("Expected SNP BP allele allele Z in "+file);
        try {
            if (Long.parseLong(x[1]) < 1) throw new NumberFormatException();
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a positive base-pair coordinate for "+x[0]);
        }
        PescaCli.numeric(x[4],"Z for "+x[0]);
        return x;
    }

    private static void checkMatrix(Path file, int n) throws IOException {
        int rows = 0;
        try (var reader = Files.newBufferedReader(file)) {
            for (String line; (line=reader.readLine()) != null;) {
                String[] x = WHITE.split(line.strip());
                if (x.length != n || ++rows > n) throw new IOException("Expected "+n+" x "+n+" signed LD matrix in "+file);
                for (String value : x) {
                    double r = PescaCli.numeric(value,"LD");
                    if (Math.abs(r) > 1.000001) throw new IOException("Signed LD exceeds [-1,1] in "+file);
                }
            }
        }
        if (rows != n) throw new IOException("Expected "+n+" LD rows in "+file);
    }

    void stage(Path work, List<String> cmd, Map<String,Object> manifest) throws Exception {
        var audited = new LinkedHashMap<String,List<Map<String,String>>>();
        for (var entry : rosters.entrySet()) {
            String key = entry.getKey();
            var paths = new ArrayList<Map<String,String>>();
            for (Path path : entry.getValue()) paths.add(Map.of("path",path.toString(),"sha256",FollowupSupport.hash(path)));
            audited.put(key,paths);
            String name = key+".list";
            Files.writeString(work.resolve(name),String.join("\n",entry.getValue().stream().map(Path::toString).toList())+"\n");
            cmd.addAll(List.of("--"+key,name));
        }
        manifest.put("locus_inputs",audited);
    }

    int verifyOutput(Path work, boolean fit, Map<String,String> o) throws IOException {
        Path file = work.resolve(fit ? "result.log" : "result.txt");
        if (!Files.isRegularFile(file)) throw new IOException("PESCA did not produce "+file.getFileName());
        int rows = 0;
        try (var reader = Files.newBufferedReader(file)) {
            if (!(fit ? FIT_HEADER : POST_HEADER).equals(reader.readLine())) throw new IOException("Unexpected PESCA result header");
            for (String line; (line=reader.readLine()) != null;) {
                String[] x = WHITE.split(line.strip());
                if (x.length != (fit ? 10 : 11)) throw new IOException("Incomplete PESCA results at row "+(rows+1));
                if (fit) {
                    for (String v : x) PescaCli.numeric(v,"PESCA fit trace");
                    if (Integer.parseInt(x[0]) != rows || Double.parseDouble(x[1]) != sites) throw new IOException("Unexpected fit iteration or SNP count");
                } else {
                    double sum = 0;
                    for (int i=8; i<11; i++) {
                        double p = PescaCli.numeric(x[i],"PESCA posterior");
                        if (p < 0 || p > 1) throw new IOException("Out-of-range posterior for "+x[0]);
                        sum += p;
                    }
                    if (sum > 1.000005) throw new IOException("Posterior classes exceed one for "+x[0]);
                }
                rows++;
            }
        }
        long expected = fit ? 1L + Integer.parseInt(o.getOrDefault("max-iter-fit","100")) : sites;
        if (rows != expected) throw new IOException("PESCA returned "+rows+" result rows; expected "+expected);
        return rows;
    }
}
