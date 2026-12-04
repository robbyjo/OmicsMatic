/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class Seqminer2Cli {
    static final String HELP = """
            seqminer2 --vcf calls.vcf.gz --chr CHROM --start BP --end BP --out NEW_DIR [--hash-input true|false]
            Extract a Seqminer2-style variant-by-sample GT matrix from a BGZF VCF with a sibling .tbi.
            Positions are one-based and inclusive. Biallelic haploid and diploid GT calls are supported.
            Missing genotypes are -9. Inspect variants.tsv before combining matrices at repeated positions.
            See docs/seqminer2.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, Set.of("vcf","chr","start","end","out","hash-input"));
            Path vcf = Path.of(required(opts,"vcf")).toAbsolutePath().normalize();
            Path index = Path.of(vcf + ".tbi");
            String chr = required(opts,"chr");
            int start = Integer.parseInt(required(opts,"start"));
            int end = Integer.parseInt(required(opts,"end"));
            if (start < 1 || start > end || end > 1 << 29)
                throw new IOException("Specify a one-based inclusive interval within the TBI limit.");
            if (!Files.isRegularFile(vcf) || !Files.isRegularFile(index)) {
                err.println("SKIPPED. Supply a readable BGZF VCF and matching .tbi from tabix -p vcf.");
                return 3;
            }
            boolean hashInput = bool(opts,"hash-input",false);
            transaction(opts,"seqminer2",(dir,manifest) -> {
                var before = Files.readAttributes(vcf,BasicFileAttributes.class);
                var indexHash = hash(index);
                if (hashInput) manifest.put("vcf_sha256",hash(vcf));
                try (var reader = new TabixReader(vcf.toString(),index.toString());
                     var matrix = Files.newBufferedWriter(dir.resolve("matrix.tsv"));
                     var variants = Files.newBufferedWriter(dir.resolve("variants.tsv"))) {
                    String line;
                    do { line = reader.readLine(); } while (line != null && line.startsWith("##"));
                    if (line == null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                        throw new IOException("Missing VCF sample header.");
                    List<String> header = Arrays.asList(line.split("\t",-1));
                    List<String> samples = header.subList(9,header.size());
                    if (new HashSet<>(samples).size()!=samples.size() || samples.stream().anyMatch(String::isBlank))
                        throw new IOException("Sample IDs must be present and unique.");
                    matrix.write("position\t" + String.join("\t",samples) + "\n");
                    variants.write("matrix_row\tposition\tid\tref\talt\n");
                    if (!reader.getChromosomes().contains(chr))
                        throw new IOException("Contig absent from index: " + chr + ". Check the assembly and chromosome spelling.");
                    var it = reader.query(chr,start-1,end);
                    long rows = 0, missing = 0, repeated = 0;
                    String last = null;
                    while (it != null && (line=it.next())!=null) {
                        String[] f = line.split("\t",-1);
                        if (f.length!=header.size()) throw new IOException("Unexpected VCF record width.");
                        String position = f[0] + ":" + f[1];
                        if (f[4].contains(",") || f[4].equals(".") || !(f[8].equals("GT") || f[8].startsWith("GT:")))
                            throw new IOException("Expected biallelic variants with GT first at " + position
                                    + ". Use a documented biallelic GT input before retrying.");
                        if (position.equals(last)) repeated++;
                        last = position;
                        matrix.write(position);
                        for (int i=9; i<f.length; i++) {
                            int call = hardCall(f[i], position);
                            if (call < 0) missing++;
                            matrix.write('\t');
                            matrix.write(Integer.toString(call));
                        }
                        matrix.write('\n');
                        variants.write(++rows + "\t" + position + "\t" + f[2] + "\t" + f[3] + "\t" + f[4] + "\n");
                    }
                    manifest.put("variant_rows",rows);
                    manifest.put("samples",samples.size());
                    manifest.put("missing_calls",missing);
                    manifest.put("repeated_position_rows",repeated);
                    StringBuilder warnings = new StringBuilder();
                    if (rows==0) warnings.append("No variants overlap the requested interval. Check bounds and assembly.\n");
                    if (missing!=0) warnings.append(missing).append(" missing GT cells use -9. Handle these as missing before statistical analysis.\n");
                    if (repeated!=0) warnings.append(repeated).append(" repeated position rows. Use variants.tsv to distinguish alleles.\n");
                    if (!warnings.isEmpty()) {
                        warnings.insert(0,"WARNINGS AND REQUIRED ACTIONS\n\n");
                        Files.writeString(dir.resolve("WARNINGS.md"),warnings);
                        err.print(warnings);
                    }
                }
                var after = Files.readAttributes(vcf,BasicFileAttributes.class);
                if (before.size()!=after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                        || !Objects.equals(before.fileKey(),after.fileKey()) || !indexHash.equals(hash(index))
                        || (hashInput && !hash(vcf).equals(manifest.get("vcf_sha256"))))
                    throw new IOException("VCF or index changed during the query. Use a stable matching pair.");
                manifest.put("vcf_bytes",before.size());
                manifest.put("vcf_modified",before.lastModifiedTime().toString());
                manifest.put("tabix_sha256",indexHash);
            });
            return 0;
        } catch (Exception e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }

    static int hardCall(String sample, String position) throws IOException {
        int colon = sample.indexOf(':');
        String gt = colon < 0 ? sample : sample.substring(0,colon);
        if (gt.length()==1) return allele(gt.charAt(0),position);
        if (gt.length()!=3 || (gt.charAt(1)!='/' && gt.charAt(1)!='|'))
            throw new IOException("Unsupported GT at " + position + ". Check haploid or diploid biallelic hard calls.");
        int a = allele(gt.charAt(0),position), b = allele(gt.charAt(2),position);
        return a<0 || b<0 ? -9 : a+b;
    }

    private static int allele(char c,String position) throws IOException {
        return switch (c) {
            case '0','1' -> c-'0';
            case '.' -> -9;
            default -> throw new IOException("Invalid biallelic GT at " + position);
        };
    }
}
