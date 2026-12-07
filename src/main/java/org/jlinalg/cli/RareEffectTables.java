/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.*;
import org.jlinalg.genetics.PlinkBedDataset.Variant;

/** Readers for the four published table members and single-gene fitted effect tables. */
final class RareEffectTables {
    private RareEffectTables() {}
    interface Row { void accept(String kind, Map<String,Integer> header, String[] fields) throws IOException; }

    static void archive(Path path, String series, List<String> columns, Row row) throws IOException {
        try (var zip = new ZipFile(path.toFile())) {
            for (String kind : List.of("binary","continuous")) {
                String member = "RareEffect_" + series + "_" + kind + ".txt";
                if (zip.stream().filter(entry -> entry.getName().equals(member)).count() != 1)
                    throw new IOException("Expected exactly one member named " + member + " in " + path);
                ZipEntry entry = zip.getEntry(member);
                if (entry.getSize() > 512L * 1024 * 1024) throw new IOException("Table exceeds 512 MiB: " + member);
                try (var reader = new BufferedReader(new InputStreamReader(zip.getInputStream(entry),StandardCharsets.UTF_8))) {
                    read(reader,kind,columns,row);
                }
            }
        }
    }

    static void read(BufferedReader reader,String kind,List<String> required,Row row) throws IOException {
        String first = reader.readLine();
        if (first == null) throw new IOException("Empty RareEffect table");
        String[] names = first.split("\t",-1);
        var header = new LinkedHashMap<String,Integer>();
        for (int i = 0; i < names.length; i++)
            if (names[i].isBlank() || header.put(names[i],i) != null) throw new IOException("Empty or repeated header: " + names[i]);
        if (!header.keySet().containsAll(required)) throw new IOException("Missing required columns " + required + ", found " + header.keySet());
        int lineNumber = 1;
        for (String line; (line = reader.readLine()) != null;) {
            lineNumber++;
            String[] fields = line.split("\t",-1);
            if (fields.length != names.length) throw new IOException("Wrong number of fields in " + kind + " table at row " + lineNumber);
            try { row.accept(kind,header,fields); }
            catch (IllegalArgumentException invalid) { throw new IOException("Invalid " + kind + " row " + lineNumber + ". " + invalid.getMessage(),invalid); }
        }
    }

    static String field(Map<String,Integer> header,String[] fields,String name) {
        Integer index = header.get(name);
        if (index == null) throw new IllegalArgumentException("Missing column " + name);
        String value = fields[index];
        if (value.isBlank()) throw new IllegalArgumentException("Empty " + name);
        return value;
    }

    static double numeric(String value) {
        return switch (value) {
            case "NA","NaN" -> Double.NaN;
            case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }

    record Effect(double beta,String ref,String alt,boolean published) {
        void check(Variant site) throws IOException {
            if (ref != null && (!ref.equalsIgnoreCase(site.allele2()) || !alt.equalsIgnoreCase(site.allele1())))
                throw new IOException("BIM A1/A2 disagree with effect ALT/REF for " + site.id());
            if (published) {
                String[] key = site.id().split(":",-1);
                if (key.length != 4 || !key[0].replaceFirst("^chr","").equals(site.chromosome().replaceFirst("^chr",""))
                    || !key[1].equals(Long.toString(site.position())) || !key[2].equalsIgnoreCase(site.allele2())
                    || !key[3].equalsIgnoreCase(site.allele1()))
                    throw new IOException("Published CHR:POS:REF:ALT disagrees with ALT-first BIM for " + site.id());
            }
        }
    }

    static Map<String,Effect> effects(Path path,String gene,String pheno,List<String> warnings) throws IOException {
        var result = new LinkedHashMap<String,Effect>();
        int[] repeated = {0};
        boolean[] publicBetas = {false};
        Row add = (kind,header,fields) -> {
            boolean published = header.containsKey("variant") && header.containsKey("beta");
            if (published) {
                publicBetas[0] = true;
                if (pheno == null) throw new IOException("Select a public phenotype using --pheno");
                if (!field(header,fields,"pheno").equals(pheno) || !field(header,fields,"gene").equals(gene)) return;
            } else {
                if (pheno != null) throw new IOException("--pheno requires a public pheno/gene/variant/beta table");
                if (header.containsKey("gene") && !field(header,fields,"gene").equals(gene)) return;
            }
            String id = field(header,fields,published ? "variant" : "MarkerID");
            double beta = numeric(field(header,fields,published ? "beta" : "BETA"));
            if (!Double.isFinite(beta)) throw new IOException("Nonfinite scoring effect for " + id);
            String ref = null, alt = null;
            if (!id.endsWith("_UR") && (header.containsKey("Allele1") || header.containsKey("Allele2"))) {
                ref = field(header,fields,"Allele1");
                alt = field(header,fields,"Allele2");
                if (Set.of("NA",".").contains(ref) && Set.of("NA",".").contains(alt)) { ref = null; alt = null; }
            }
            if (result.putIfAbsent(id,new Effect(beta,ref,alt,published)) != null) repeated[0]++;
        };
        if (path.toString().endsWith(".zip"))
            archive(path,"variant_effect",List.of("pheno","gene","variant","beta","PEV"),add);
        else try (var reader = FollowupSupport.textReader(path)) { read(reader,"effects",List.of(),add); }
        if (result.isEmpty()) throw new IOException("No fitted effects for gene " + gene + (pheno == null ? "" : " and phenotype " + pheno));
        if (publicBetas[0]) warnings.add("The public study table labels beta without stating its training allele. Scoring assumes ALT, as in the archived engine. Verify this assumption before interpreting scores.");
        if (repeated[0] != 0) warnings.add("Repeated effect IDs: " + repeated[0] + ". Scoring uses the first matching row as in the archived script.");
        return result;
    }
}
