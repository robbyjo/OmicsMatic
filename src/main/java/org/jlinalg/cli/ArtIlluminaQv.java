/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/**
 * P247 evaluation on Zenodo 15879519, QV/{full,loo}_{sim,illumina}.csv.gz.
 * Follows tprodanov/locityper-bench ed5c5b4, plots/barplots-rev.r and plots/common.r.
 * The table supplies the prediction-to-assembly alignments. No reads are simulated here.
 */
final class ArtIlluminaQv {
    private ArtIlluminaQv() {}

    // Prodanov et al., Locityper enables targeted genotyping of complex polymorphic genes,
    // https://doi.org/10.1038/s41588-025-02362-4 (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/).
    // Supplementary Table 1: sorted locus IDs from column D where column F is CMRG.
    // Use exact membership. MUC1 and MUC5B belong to CMRG, for example, but MUC4 does not.
    static final Set<String> CMRG = Set.of("""
            A4GALT ABCG8 ABO ABR AFP AGL AGRN ALOXE3 ANKRD11 ANO7 APOBEC1 APOBEC3H APOC1 ARHGEF10 AXIN1
            B3GAT3 BAX BFSP2 BLOC1S3 BRAF BSG BTRC C3 CALR3 CANT1 CASP10 CBR3 CBS CD247 CD4 CDH15 CDH17 CHL1
            CHRNA4 CLCN7 CNR2 COL18A1 COL6A1 COX14 COX6B1 CREB3L3 CTDP1 CYB5R3 CYP2G1P CYP4F12 CYP4F3 D2HGDH
            DAZL DCLRE1C DEAF1 DMPK DNMT3L DOK7 DPY19L2 DRD4 DSPP ECHS1 EEF1A2 EIF2B5 ENO3 ESPN ESRRA ETFB
            ETHE1 EXTL2 F7 FAT1 FCGR2B FCGR3A FGF3 FGFRL1 FKBP8 FLAD1 FLG FLT4 FOXN1 FSCN2 FUT1 FXN G6PC3
            GAK GALR1 GALT GCSH GDF3 GIP GOLGA3 GP1BA GP6 GPI GPIHBP1 GRIN1 GUSB H19 HBG1 HBM HCN2 HCN3
            HMGCL HMX1 HNF1A HOXB8 HPD HSD11B2 HYAL1 HYDIN IFITM3 IFNL3 IKBKB IMPA1 INPP5E INSL3 JAG2 KCNE1
            KCNV2 KDM2B KISS1 KISS1R KLF11 KLF14 KLK4 KMT2C KNG1 KRTAP1-1 LAMB1 LBR LIPN LIX1 LMF1 LMNB2
            LRIG2 LZTFL1 MAFA MAN1B1 MARVELD2 MASP2 MBOAT7 MC1R MDK MLC1 MLPH MOGS MPG MST1R MUC1 MUC5B MUSK
            MYO9B MYOT MYT1 NACA NDUFA6 NDUFAF1 NDUFB1 NDUFV3 NLRP12 NLRP2 NOD1 NPM1 NPPA OPRL1 ORC6 P2RX2
            P2RX5 PAPSS2 PCBP1 PCCB PCDHA10 PCMT1 PDE6B PDLIM3 PDPK1 PDSS1 PEX5 PGAM5 PHKG2 PIGV PKD1 PKN3
            PLTP PNKP PPIA PPIP5K1 PRG4 PRKCG PROZ PSPH PTEN PTK6 PTPRC PXDN RFX2 RGPD3 RHCE RHOA RNF212
            RNF213 RPIA RPL22 RPN1 SAR1B SBK3 SEC63 SEMG1 SERPINF2 SH2B1 SIGLEC16 SLC17A5 SLC22A1 SLC22A12
            SLC27A4 SLC27A5 SLC29A4 SLC6A18 SLC6A3 SMG1 SMOC2 SNTG2 SOHLH1 SPI1 SPRN SRR SSTR5 STK11 STXBP2
            SUZ12 TBXA2R TCF3 TERT THBS2 TJP2 TM4SF19 TMC6 TNNI3 TNNT1 TPCN2 TPO TRAPPC10 TRBV9 TRMT1 TRPM4
            TTC37 TTLL1 TUBGCP6 TYK2 TYMS UGT2A1 UNKL USP8 UVSSA VANGL1 VKORC1 ZAN ZNF141 ZNF419 ZNF469
            """.strip().split("\\s+"));

    private static final String FULL = "sample\tlocus\tgenotype\tquality\ttotal_reads\tunexpl_reads"
            + "\tweight_dist\twarnings\tquery_type\tedit\tsize\tdiv\tqv";
    private static final String LOO = FULL + "\tavail_edit\tavail_size\tavail_div\tavail_qv";
    private static final String HEADER = "panel\tsamples\tloci\trows\tgenotype_rows\toutside_cmrg_haplotypes"
            + "\tcmrg_loci\tunavailable_haplotypes\thaplotypes\tinfinite_qv\tmean_qv\tmedian_qv"
            + "\tlt17\tfrom17_lt23\tfrom23_lt33\tfrom33_lt43\tge43\tge33"
            + "\tfrac_lt17\tfrac_from17_lt23\tfrac_from23_lt33\tfrac_from33_lt43\tfrac_ge43\tfrac_ge33\n";
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9][A-Za-z0-9._-]*");
    private static final Pattern NONNEGATIVE = Pattern.compile("[0-9]+(?:\\.[0-9]+)?");
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern WARNING = Pattern.compile("[!-~]+");

    private record Key(String sample, String locus) {}
    private record Alignment(int edits, int size, double qv) {}
    private record Row(Alignment predicted, Alignment available) {}

    static boolean summarize(Path table, Path output, List<String> warnings) throws IOException {
        var totals = new Totals();
        boolean loo;
        try (var reader = FollowupSupport.textReader(table)) {
            String header;
            long line = 0;
            do {
                header = reader.readLine();
                line++;
            } while (header != null && header.startsWith("#"));
            loo = LOO.equals(header);
            if (!loo && !FULL.equals(header))
                throw bad(line, "Expected the original tab-separated Locityper full or LOO evaluation header.");

            // Each released sample-locus block contains two haplotypes and a pooled genotype.
            // Check the entire block even when it contributes nothing to the final denominator.
            for (String first; (first = reader.readLine()) != null;) {
                String[] f = fields(first, ++line, loo);
                validateMetadata(f, line, loo);
                Row a = row(f, line, true, loo);
                Row b = companion(reader.readLine(), ++line, f, true, loo);
                Row gt = companion(reader.readLine(), ++line, f, false, loo);
                checkSum(a.predicted, b.predicted, gt.predicted, line);
                if (loo) checkSum(a.available, b.available, gt.available, line);
                totals.add(new Key(f[0], f[1]), a.predicted, b.predicted, line);
            }
        }
        String report = totals.report(loo, warnings);
        Path file = output.resolve("summary.tsv");
        var writer = Files.newBufferedWriter(file, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try (writer) {
            writer.write(report);
        } catch (IOException e) {
            try { Files.deleteIfExists(file); }
            catch (IOException cleanup) { e.addSuppressed(cleanup); }
            throw e;
        }
        return !totals.scores.isEmpty();
    }

    private static IOException bad(long line, String reason) {
        return new IOException("Invalid Locityper QV data at line " + line + ". " + reason);
    }

    private static String[] fields(String text, long line, boolean loo) throws IOException {
        if (text == null) throw bad(line, "Incomplete hap, hap, gt block.");
        String[] fields = text.split("\t", -1);
        if (fields.length != (loo ? 17 : 13)) throw bad(line, "Unexpected number of columns.");
        return fields;
    }

    private static void validateMetadata(String[] f, long line, boolean loo) throws IOException {
        if (!ID.matcher(f[0]).matches() || !ID.matcher(f[1]).matches())
            throw bad(line, "Check the sample and locus identifiers.");
        String[] genotype = f[2].split(",", -1);
        if (genotype.length != 2 || !ID.matcher(genotype[0]).matches() || !ID.matcher(genotype[1]).matches())
            throw bad(line, "Expected a pair of predicted haplotype IDs.");
        for (String id : genotype)
            if (loo && (id.equals(f[0] + ".1") || id.equals(f[0] + ".2")))
                throw bad(line, "Sample haplotype present in the leave-one-out prediction.");
        number(f[3], line);
        if (integer(f[4], line) < integer(f[5], line)) throw bad(line, "Unexplained reads exceed total reads.");
        number(f[6], line);
        if (!WARNING.matcher(f[7]).matches()) throw bad(line, "Missing or invalid warnings field.");
    }

    private static Row companion(String text, long line, String[] first, boolean hap, boolean loo) throws IOException {
        String[] f = fields(text, line, loo);
        if (!Arrays.equals(first, 0, 8, f, 0, 8)) throw bad(line, "Inconsistent sample, locus or call metadata.");
        return row(f, line, hap, loo);
    }

    private static Row row(String[] f, long line, boolean hap, boolean loo) throws IOException {
        if (!f[8].equals(hap ? "hap" : "gt")) throw bad(line, "Expected query types hap, hap, gt in order.");
        Alignment predicted = alignment(f, 9, line);
        Alignment available = loo ? alignment(f, 13, line) : null;
        if (loo && (predicted == null) != (available == null))
            throw bad(line, "Prediction and availability have different missing status.");
        return new Row(predicted, available);
    }

    private static int integer(String token, long line) throws IOException {
        if (!INTEGER.matcher(token).matches()) throw bad(line, "Expected a nonnegative integer.");
        try { return Integer.parseInt(token); }
        catch (NumberFormatException e) { throw bad(line, "Integer exceeds the supported range."); }
    }

    private static double number(String token, long line) throws IOException {
        if (!NONNEGATIVE.matcher(token).matches()) throw bad(line, "Expected a nonnegative decimal.");
        double x = Double.parseDouble(token);
        if (!Double.isFinite(x)) throw bad(line, "Decimal exceeds the supported range.");
        return x;
    }

    private static Alignment alignment(String[] f, int i, long line) throws IOException {
        if (f[i].equals("NA") && f[i+1].equals("NA") && f[i+2].equals("NA") && f[i+3].equals("NA"))
            return null;
        int edits = integer(f[i], line);
        int size = integer(f[i+1], line);
        if (size == 0 || edits > size) throw bad(line, "Check the edit count and alignment size.");
        double ratio = (double) edits / size;
        // The released tables print div and qv separately to nine decimal places.
        // Verify both from raw counts. A rounded divergence is not an input to the QV formula.
        if (Math.abs(number(f[i+2], line) - ratio) > 5.001e-10)
            throw bad(line, "Divergence disagrees with edits and size.");
        if (edits == 0) {
            if (!f[i+3].equals("inf") && !f[i+3].equals("Inf"))
                throw bad(line, "A zero-edit alignment requires infinite QV.");
            return new Alignment(edits, size, Double.POSITIVE_INFINITY);
        }
        double qv = number(f[i+3], line);
        if (Math.abs(qv + 10 * Math.log10(ratio)) > 5.001e-10)
            throw bad(line, "QV disagrees with edits and size.");
        return new Alignment(edits, size, qv);
    }

    private static void checkSum(Alignment a, Alignment b, Alignment gt, long line) throws IOException {
        if (a == null || b == null) {
            if (gt != null) throw bad(line, "Genotype score without both haplotypes.");
        } else if (gt == null || (long) a.edits + b.edits != gt.edits || (long) a.size + b.size != gt.size) {
            throw bad(line, "Genotype alignment disagrees with haplotype totals.");
        }
    }

    private static final class Totals {
        final Set<Key> pairs = new HashSet<>();
        final Set<String> samples = new HashSet<>(), loci = new HashSet<>();
        final List<Double> scores = new ArrayList<>();
        final int[] bins = new int[5];
        int outside, missing, infinite;

        void add(Key key, Alignment a, Alignment b, long line) throws IOException {
            if (!pairs.add(key)) throw bad(line, "Repeated sample and locus block.");
            samples.add(key.sample);
            loci.add(key.locus);
            if (!CMRG.contains(key.locus)) {
                outside += 2;
                return;
            }
            score(a);
            score(b);
        }

        void score(Alignment alignment) {
            if (alignment == null) {
                missing++;
                return;
            }
            // common.r group_qvs uses right-open bins on the original QV. Only later
            // does bound_qv replace infinite values for computing the mean and median.
            double x = alignment.qv;
            bins[x < 17 ? 0 : x < 23 ? 1 : x < 33 ? 2 : x < 43 ? 3 : 4]++;
            if (Double.isInfinite(x)) {
                infinite++;
                x = Math.max(40.0, -10 * Math.log10(0.5 / alignment.size));
            }
            scores.add(x);
        }

        String report(boolean loo, List<String> warnings) {
            long selected = loci.stream().filter(CMRG::contains).count();
            int n = scores.size();
            if (selected != CMRG.size() || loci.size() != 326 || samples.size() != 40 && samples.size() != 44
                    || pairs.size() != (long) samples.size() * loci.size())
                warnings.add("PARTIAL TABLE. Check sample and locus coverage. The original tables contain 326 loci"
                        + " including 256 CMRG loci, with 40 observed or 44 simulated samples.");
            if (outside != 0) warnings.add("CMRG SELECTION. Excluded " + outside
                    + " haplotype rows outside the targets in Supplementary Table 1.");
            if (missing != 0) warnings.add("UNAVAILABLE. Excluded " + missing
                    + " CMRG haplotypes without a QV. A scored partner remains eligible.");
            if (infinite != 0) warnings.add("INFINITE QV. Counted " + infinite
                    + " exact matches in the highest bin. Mean and median use the study's alignment-size correction.");
            if (n == 0) warnings.add("NO_RESULT. Supply scored haplotypes at the CMRG loci.");

            double[] values = scores.stream().mapToDouble(Double::doubleValue).sorted().toArray();
            StringBuilder text = new StringBuilder(HEADER);
            text.append(loo ? "loo" : "full").append('\t').append(samples.size()).append('\t').append(loci.size())
                    .append('\t').append(3L * pairs.size()).append('\t').append(pairs.size()).append('\t').append(outside)
                    .append('\t').append(selected).append('\t').append(missing).append('\t').append(n).append('\t').append(infinite);
            if (n == 0) text.append("\tNA\tNA");
            else text.append('\t').append(Arrays.stream(values).average().orElseThrow())
                    .append('\t').append((values[(n-1)/2] + values[n/2]) / 2);
            int[] counts = {bins[0], bins[1], bins[2], bins[3], bins[4], bins[3] + bins[4]};
            for (int count : counts) text.append('\t').append(count);
            for (int count : counts) text.append('\t').append(n == 0 ? "NA" : Double.toString((double) count / n));
            return text.append('\n').toString();
        }
    }
}
