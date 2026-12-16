/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

/** Physical positions and centimorgan interpolation in tskibd v0.0.2. */
final class TskibdRate {
    static final long UINT_MAX = 4_294_967_295L;
    private final long[] bp;
    private final double[] cm;

    private TskibdRate(long[] physical, double[] genetic) {
        bp=physical;
        cm=genetic;
    }

    static TskibdRate constant(long bpPerCm) {
        if (bpPerCm < 1 || bpPerCm > UINT_MAX)
            throw new IllegalArgumentException("--bp-per-cm must be in 1..4294967295");
        return new TskibdRate(new long[]{0,bpPerCm},new double[]{0,1});
    }

    static TskibdRate read(Path map) throws IOException {
        var physical=new ArrayList<Long>();
        var genetic=new ArrayList<Double>();
        try (var input=Files.newBufferedReader(map)) {
            int row=0;
            for (String line;(line=input.readLine())!=null;) {
                row++;
                var fields=line.strip().split("\\s+");
                if (fields.length!=2) throw new IOException("Expected a headerless bp cM map with two columns at row "+row);
                long x=Long.parseLong(fields[0]);
                double y=Double.parseDouble(fields[1]);
                if (x<0 || x>UINT_MAX || !Double.isFinite(y) || y<0)
                    throw new IOException("Invalid bp or cM coordinate at map row "+row);
                if (!physical.isEmpty() && (x<=physical.get(physical.size()-1) || y<=genetic.get(genetic.size()-1)))
                    throw new IOException("Both input bp and cM map coordinates must strictly increase at row "+row);
                if (physical.isEmpty() && x!=0) {
                    physical.add(0L);
                    genetic.add(0.0);
                }
                physical.add(x);
                genetic.add(y);
            }
        } catch (NumberFormatException e) {
            throw new IOException("Use a headerless map containing integer bp and finite numeric cM",e);
        }
        if (physical.size()<2) throw new IOException("The map needs at least one strictly positive bp position");
        return new TskibdRate(physical.stream().mapToLong(Long::longValue).toArray(),genetic.stream().mapToDouble(Double::doubleValue).toArray());
    }

    double toCm(long x) {
        int i=Arrays.binarySearch(bp,x);
        if (i<0) i=-i-2;
        double rate=i+1<bp.length ? (cm[i+1]-cm[i])/(bp[i+1]-bp[i]) : cm[i]/bp[i];
        return cm[i]+rate*(x-bp[i]);
    }
}
