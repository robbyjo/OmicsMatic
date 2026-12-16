/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import org.jlinalg.cli.SniparData.*;
import org.jlinalg.cli.SniparModel.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.stats.NumpyRandomState;

record SniparReport(TableWriter segments, TableWriter markers, TableWriter sharing, TableWriter qc,
                    TableWriter states) {
    static final class Totals {
        final double[] cm = new double[3];
        final long[] bp = new long[3];
        double spanCm;
        long spanBp;
        int chromosomes, jointlyCalled, retained;

        void add(Totals t) {
            for (int i = 0; i < 3; i++) {
                cm[i] += t.cm[i];
                bp[i] += t.bp[i];
            }
            spanCm += t.spanCm;
            spanBp += t.spanBp;
            chromosomes += t.chromosomes;
            jointlyCalled += t.jointlyCalled;
            retained += t.retained;
        }

        void write(TableWriter output, Pair pair, String scope) throws IOException {
            double coveredCm = cm[0]+cm[1]+cm[2];
            long coveredBp = bp[0]+bp[1]+bp[2];
            if (!(coveredCm > 0 && coveredBp > 0))
                throw new IOException("No positive segment lengths for " + pair + " on " + scope
                        + ". Check marker density and chromosome maps");
            output.printRecord(pair.id1(),pair.id2(),scope,chromosomes,retained,jointlyCalled,
                    cm[0],cm[1],cm[2],spanCm,coveredCm,(cm[2]+0.5*cm[1])/coveredCm,
                    bp[0],bp[1],bp[2],spanBp,coveredBp,(bp[2]+0.5*bp[1])/coveredBp);
        }
    }

    void analyze(Block block, Samples samples, List<Totals> totals, NumpyRandomState rng,
                 double error, double minCm) throws IOException {
        block.check();
        int chr = block.chromosome;
        List<Marker> snps = block.markers;
        int n = snps.size();
        int[] draw = SniparModel.sample(samples.expanded(),rng);
        Chromosome model = new Chromosome(snps,draw,error);
        qc.printRecord(chr,block.studyFiltered,block.siblingFiltered,n,samples.pairs().size(),
                samples.famRows().length,samples.expanded().length,draw.length);
        for (int i = 0; i < n; i++) {
            Marker m = snps.get(i);
            markers.printRecord(chr,m.id(),m.bp(),m.cm(),m.frequency(),model.ld[i],1/model.ld[i]);
        }
        for (int p = 0; p < samples.pairs().size(); p++) {
            Pair pair = samples.pairs().get(p);
            Path path = model.infer(samples.indices().get(pair.id1()),samples.indices().get(pair.id2()),minCm);
            if (path.observed() == 0) throw new IOException("No jointly called markers for " + pair
                    + " on chromosome " + chr + ". Review sample call rates");
            if (states != null) {
                for (int i = 0; i < n; i++)
                    states.printRecord(pair.id1(),pair.id2(),chr,snps.get(i).id(),path.raw()[i],path.smoothed()[i]);
            }
            Totals t = new Totals();
            t.chromosomes = 1;
            t.jointlyCalled = path.observed();
            t.retained = n;
            t.spanCm = snps.get(n-1).cm()-snps.get(0).cm();
            t.spanBp = snps.get(n-1).bp()-snps.get(0).bp();
            for (Segment part : path.segments()) {
                Marker a = snps.get(part.first()), b = snps.get(part.last());
                double length = b.cm()-a.cm();
                segments.printRecord(pair.id1(),pair.id2(),part.state(),chr,a.bp(),b.bp(),a.id(),b.id(),length);
                t.cm[part.state()] += length;
                t.bp[part.state()] += b.bp()-a.bp();
            }
            t.write(sharing,pair,Integer.toString(chr));
            totals.get(p).add(t);
        }
    }
}
