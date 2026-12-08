/* SPDX-License-Identifier: GPL-3.0-or-later */
import ibdseq.*;
import vcf.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Reads numerical evidence from the distributed, unmodified IBDseq r1206 JAR. */
class IbdseqScoreOracle {
    public static void main(String[] args) throws Exception {
        if (args.length != 12) throw new IllegalArgumentException("VCF pairs output chromosome minAlleles window maxR2 errorMax errorProp ibdLod ibdTrim excludedSamples");
        String chrom = args[3].equals(".") ? null : args[3];
        var data = new VcfMarkerData(new File(args[0]), false, null, args[11].equals(".") ? null : new File(args[11]), chrom,
                Integer.parseInt(args[4]), Integer.parseInt(args[5]), Float.parseFloat(args[6]));
        var kernel = new IbdScorer(Float.parseFloat(args[7]), Float.parseFloat(args[8]));
        var scores = new IbdScores(kernel, data);
        var worker = new ProduceIbd(null, null, data, scores, Float.parseFloat(args[9]), Float.parseFloat(args[10]));
        var score = ProduceIbd.class.getDeclaredMethod("score", int.class, int.class, int.class, boolean.class);
        score.setAccessible(true);
        var samples = Arrays.asList(data.samples().ids());
        try (var pairs = Files.newBufferedReader(Path.of(args[1]));
             var out = Files.newBufferedWriter(Path.of(args[2]), StandardOpenOption.CREATE_NEW)) {
            if (!"sample1\tsample2".equals(pairs.readLine())) throw new IllegalArgumentException("Unexpected pair file");
            out.write("sample1\tsample2\tchrom\tpos\tminor_index\tminor_copies\tfrequency\tdose1\tdose2\tld_excluded\traw_lod\tused_lod\n");
            for (String line; (line = pairs.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                int a = samples.indexOf(fields[0]), b = samples.indexOf(fields[1]);
                if (a < 0 || b < 0) throw new IllegalArgumentException("Unknown sample");
                for (int i = 0; i < data.nMarkers(); i++) {
                    var md = data.get(i);
                    byte minor = md.minorAllele();
                    int left = md.dose(a, minor), right = md.dose(b, minor);
                    float maf = md.alleleFrequency(minor);
                    double raw = a == b ? kernel.hbdScore(left, maf) : kernel.ibdScore(left, right, maf);
                    double used = (double) score.invoke(worker, a, b, i, data.isCorrelated(i));
                    out.write(String.join("\t", fields[0], fields[1], md.marker().chrom(), "" + md.marker().pos(),
                            "" + minor, "" + md.alleleCount(minor), "" + maf, "" + left, "" + right,
                            "" + data.isCorrelated(i), "" + raw, "" + used));
                    out.newLine();
                }
            }
        }
    }
}
