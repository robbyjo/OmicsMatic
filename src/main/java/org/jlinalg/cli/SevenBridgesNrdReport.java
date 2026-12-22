/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Per-sample concordance records from bcftools 1.9 vcfstats.c. Rows refer to input 1. */
final class SevenBridgesNrdReport {
    private SevenBridgesNrdReport() {}
    enum Kind { SNP, INDEL }
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.:-]{0,255}");
    private static final Pattern COUNT = Pattern.compile("[0-9]{1,19}");
    private static final Pattern PERCENT = Pattern.compile("[0-9]{1,3}\\.[0-9]{3}");
    private static final Pattern RSQ = Pattern.compile("-?[0-9]{1,3}(?:\\.[0-9]{1,6})?");
    static final String[] GENOTYPES = {"RR","RA","AA","ALT_ALT","MISSING"};

    static boolean validId(String id) { return ID.matcher(id).matches(); }

    static final class Counts {
        // The fourth and fifth states are retained for audit but excluded from NRD.
        private final long[] cells = new long[25];
        private String percent, r2;
        private long[] reported;
        private boolean hasTable;

        void add(Counts other) {
            for (int i=0; i<cells.length; i++) cells[i] = Math.addExact(cells[i], other.cells[i]);
        }

        private long[] summary() {
            return new long[]{cells[0],cells[6],cells[12],Math.addExact(cells[1],cells[2]),
                    Math.addExact(cells[5],cells[7]),Math.addExact(cells[10],cells[11])};
        }

        long discordant() {
            long[] s = summary();
            return Math.addExact(s[3],Math.addExact(s[4],s[5]));
        }

        long informative() { return Math.addExact(discordant(),Math.addExact(cells[6],cells[12])); }

        private void validate() throws IOException {
            if (!hasTable || reported==null) throw new IOException("Incomplete sample. Include both SNP and indel sample summaries and tables");
            if (!Arrays.equals(reported,summary())) throw new IOException("Genotype table disagrees with the six reported counts");
            // Printed values are rounded to three places, with 0.000 for 0/0.
            double value = informative()==0 ? 0 : 100.0 * discordant() / informative();
            if (Math.abs(Double.parseDouble(percent)-value)>0.000500001)
                throw new IOException("Printed NRD disagrees with the counts");
        }

        private void accept(String[] f, boolean table) throws IOException {
            if (table) {
                if (hasTable || f.length!=27) throw new IOException("Expected one 5 by 5 genotype table");
                for (int i=0; i<cells.length; i++) cells[i]=count(f[i+2]);
                hasTable=true;
            } else {
                if (reported!=null || f.length!=11 || !"2".equals(f[1]) || !PERCENT.matcher(f[3]).matches()
                        || !RSQ.matcher(f[10]).matches()) throw new IOException("Expected one bcftools 1.9 sample summary for set 2");
                percent=f[3];
                r2=f[10];
                reported=new long[6];
                for (int i=0; i<reported.length; i++) reported[i]=count(f[i+4]);
            }
        }

        String fields() {
            var fields=new StringJoiner("\t");
            for (long n:summary()) fields.add(Long.toString(n));
            long d=discordant(), n=informative();
            String fraction=n==0 ? "-" : BigDecimal.valueOf(d).divide(BigDecimal.valueOf(n),MathContext.DECIMAL128).toPlainString();
            return fields.add(""+d).add(""+n).add(fraction).add(Objects.toString(percent,"-"))
                    .add(Objects.toString(r2,"-")).toString();
        }

        String table() {
            var row=new StringBuilder();
            for (long cell:cells) row.append('\t').append(cell);
            return row.toString();
        }
    }

    static EnumMap<Kind,Counts> pair() {
        var pair=new EnumMap<Kind,Counts>(Kind.class);
        for (Kind kind:Kind.values()) pair.put(kind,new Counts());
        return pair;
    }

    private static long count(String text) throws IOException {
        if (COUNT.matcher(text).matches()) {
            try { return Long.parseLong(text); } catch (NumberFormatException tooLarge) { /* reject below */ }
        }
        throw new IOException("Expected a nonnegative 64-bit integer count");
    }

    static Map<String,EnumMap<Kind,Counts>> read(Path file) throws IOException {
        var samples=new LinkedHashMap<String,EnumMap<Kind,Counts>>();
        int line=0;
        try (var in=FollowupSupport.textReader(file)) {
            for (String text; (text=in.readLine())!=null;) {
                line++;
                if (!text.startsWith("GC")) continue;
                String[] f=text.split("\t",-1);
                Kind kind=switch (f[0]) {
                    case "GCsS","GCTs" -> Kind.SNP;
                    case "GCiS","GCTi" -> Kind.INDEL;
                    default -> null;
                };
                if (kind==null) continue;
                boolean table=f[0].startsWith("GCT");
                int column=table ? 1 : 2;
                if (f.length<=column || !validId(f[column])) throw new IOException("Invalid or missing sample identifier");
                samples.computeIfAbsent(f[column],key->pair()).get(kind).accept(f,table);
            }
            if (samples.isEmpty()) throw new IOException("Supply bcftools 1.9 stats from two inputs with -s and complete GCsS/GCiS/GCTs/GCTi records");
            for (var sample:samples.values()) for (Counts c:sample.values()) c.validate();
        } catch (IOException e) {
            throw new IOException(file.getFileName()+" (read through line "+line+"). "+e.getMessage(),e);
        }
        return samples;
    }
}
