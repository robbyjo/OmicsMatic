/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Match one study's signed Z scores to its signed LD matrix before either CAVIAR implementation reads it. */
final class CaviarInputs {
    record Locus(List<FinemapTables.Variant> axis, Path z, Path ld) {}
    private CaviarInputs() {}

    static Locus read(Map<String,String> options, Path work, List<String> warnings) throws IOException {
        Path z = requireFile(options,"z");
        Path ld = requireFile(options,"ld");
        String mode = options.getOrDefault("alignment","alleles");
        if (!Set.of("alleles","ids","raw").contains(mode))
            throw new IOException("Choose --alignment alleles, ids or raw.");
        Files.createDirectories(work);
        boolean annotated = mode.equals("alleles");
        Path axis;
        if (options.containsKey("ld-variants")) {
            if (mode.equals("raw")) throw new IOException("Use --alignment ids or alleles with a separate --ld-variants file.");
            axis=requireFile(options,"ld-variants");
        } else if (annotated) {
            throw new IOException("Allele-aware input needs --ld-variants with rsid chromosome position allele1 allele2. For an ID-keyed matrix, select --alignment ids.");
        } else if (mode.equals("ids")) {
            axis=work.resolve("keyed-axis.txt");
            Path dense=work.resolve("keyed-matrix.txt");
            unpackKeyed(ld,axis,dense);
            ld=dense;
        } else {
            axis=work.resolve("positional-axis.txt");
            try (var in=VisiumInputs.reader(z); var out=Files.newBufferedWriter(axis)) {
                String line=in.readLine();
                if (Arrays.asList(FinemapTables.fields(line)).equals(List.of("rsid","z"))) line=in.readLine();
                for (;line!=null;line=in.readLine()) {
                    String[] pair=FinemapTables.fields(line);
                    if (pair.length!=2) throw new IOException("Expected one variant ID and one signed Z per row.");
                    out.write(pair[0]);out.newLine();
                }
            }
        }
        Path rawZ=work.resolve("locus.z"), rawLd=work.resolve("locus.ld");
        var variants=EcaviarInputs.study(z,axis,ld,annotated,rawZ,rawLd);
        if (!annotated) warnings.add(mode.equals("raw")
            ? "Raw LD has no independent variant axis. Verify that its rows and columns follow the Z-file order and the same dosage alleles."
            : "Variant IDs and order match. Verify the signed Z scores and LD correlations use the same coded alleles.");
        var locus=new Locus(List.copyOf(variants),rawZ,rawLd);
        return switch (options.getOrDefault("profile","standard")) {
            case "standard" -> locus;
            case "p104" -> p104(locus,work,warnings);
            default -> throw new IOException("Choose --profile standard or p104.");
        };
    }

    private static Locus p104(Locus locus, Path work, List<String> warnings) throws IOException {
        var variants=new java.util.ArrayList<FinemapTables.Variant>();
        var keep=new java.util.BitSet(locus.axis().size());
        double maximum=0;
        Path selectedZ=work.resolve("p104.z");
        try (var in=Files.newBufferedReader(locus.z());var out=Files.newBufferedWriter(selectedZ)) {
            for (int i=0;i<locus.axis().size();i++) {
                String line=in.readLine();
                double z=Double.parseDouble(FinemapTables.fields(line)[1]);
                if (z==0) continue;
                maximum=Math.max(maximum,Math.abs(z));
                variants.add(locus.axis().get(i));keep.set(i);out.write(line);out.newLine();
            }
        }
        if (variants.size()!=locus.axis().size())
            warnings.add("P104 excluded "+(locus.axis().size()-variants.size())+" zero-Z variants and their LD rows and columns.");
        if (variants.size()<2)
            throw new NoSuchFileException("P104 locus is ineligible: fewer than two nonzero-Z variants remain to form an LD pair.");
        if (maximum<2)
            throw new NoSuchFileException("P104 locus is ineligible: maximum absolute Z is "+maximum+" (required at least 2).");
        if (variants.size()==locus.axis().size()) return locus;
        Path selectedLd=work.resolve("p104.ld");
        try (var in=Files.newBufferedReader(locus.ld());var out=Files.newBufferedWriter(selectedLd)) {
            for (int i=0;i<locus.axis().size();i++) {
                String line=in.readLine();
                if (!keep.get(i)) continue;
                String[] row=FinemapTables.fields(line);
                int first=keep.nextSetBit(0);
                for (int j=first;j>=0;j=keep.nextSetBit(j+1)) {
                    if (j!=first) out.write('\t');
                    out.write(row[j]);
                }
                out.newLine();
            }
        }
        return new Locus(List.copyOf(variants),selectedZ,selectedLd);
    }

    static Path requireFile(Map<String,String> options,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(options,key));
        if (!Files.exists(p)) throw new NoSuchFileException("Missing --"+key+" file "+p);
        if (!Files.isRegularFile(p)) throw new IOException("Expected a regular --"+key+" file.");
        return p;
    }

    private static void unpackKeyed(Path source, Path axis, Path matrix) throws IOException {
        try (var in=VisiumInputs.reader(source);var names=Files.newBufferedWriter(axis);var out=Files.newBufferedWriter(matrix)) {
            String[] header=FinemapTables.fields(in.readLine());
            if (header.length<2 || !header[0].equals("rsid"))
                throw new IOException("A keyed LD file starts with rsid followed by the ordered variant IDs. For a dense original LD file, provide --ld-variants or use --alignment raw.");
            for (int i=1;i<header.length;i++) {
                String[] row=FinemapTables.fields(in.readLine());
                if (row.length!=header.length || !row[0].equals(header[i]))
                    throw new IOException("Keyed LD row does not match the LD column order at variant "+header[i]+".");
                names.write(row[0]);names.newLine();
                out.write(String.join("\t",Arrays.copyOfRange(row,1,row.length)));out.newLine();
            }
            if (in.readLine()!=null) throw new IOException("Keyed LD file has extra rows.");
        }
    }
}
