/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.xwas.LdscHeritability;
import static org.jlinalg.cli.LdscCalibration.*;

/** Process one prepared reference population at a time. No implicit QC or alignment. */
final class LdscPanel {
    private static final String HEADER =
            "ANALYSIS\tMARKER\tCHI2\tLD\tWEIGHT_LD\tN\tRESIDUAL_BETA\tREFERENCE_BETA";

    private final Set<String> markers = new HashSet<>();
    private double[] chi = new double[1024];
    private double[] ld = new double[1024];
    private double[] weight = new double[1024];
    private double[] sample = new double[1024];
    private final Sum cross = new Sum(), squares = new Sum();
    private final Model model;

    private static final class Sum {
        double total, remainder;
        void add(double x) throws IOException {
            double next = total + x;
            if (!Double.isFinite(next)) throw new IOException("Effect calibration overflow");
            remainder += Math.abs(total) >= Math.abs(x) ? (total-next)+x : (x-next)+total;
            total = next;
        }
        double value() { return total + remainder; }
    }

    private LdscPanel(Model model) {
        this.model = model;
    }

    static void process(Path path, Map<String,Model> models) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Expected panel header " + HEADER);
            String line;
            LdscPanel group = null;
            int row = 1;
            while ((line = reader.readLine()) != null) {
                row++;
                var v = line.split("\t",-1);
                if (v.length != 8) throw new IOException("Expected eight columns at panel line " + row);
                Model current = models.get(v[0]);
                if (current == null || !current.estimate)
                    throw new IOException("Panel line " + row + " needs a matching fit model");
                if (group == null || current != group.model) {
                    if (group != null) group.finish();
                    if (current.panelRows != 0)
                        throw new IOException("Keep all rows for " + v[0] + " together in genome order");
                    group = new LdscPanel(current);
                }
                try {
                    group.add(v);
                } catch (IOException e) {
                    throw new IOException("Panel line " + row + ". " + e.getMessage(),e);
                }
            }
            if (group != null) group.finish();
        }
        for (var model : models.values()) if (model.estimate && model.panelRows == 0)
            throw new IOException("Missing panel population for " + model.id);
    }

    private void add(String[] v) throws IOException {
        int i = markers.size();
        if (i >= LdscHeritability.MAXIMUM_ROWS) throw new IOException("Reference exceeds LDSC row limit");
        if (!markers.add(identifier(v[1]))) throw new IOException("Duplicate reference marker " + v[1]);
        if (i == chi.length) {
            int size = Math.min(2*i,LdscHeritability.MAXIMUM_ROWS);
            chi = Arrays.copyOf(chi,size);
            ld = Arrays.copyOf(ld,size);
            weight = Arrays.copyOf(weight,size);
            sample = Arrays.copyOf(sample,size);
        }
        chi[i] = number(v[2],"CHI2");
        ld[i] = number(v[3],"LD");
        weight[i] = number(v[4],"WEIGHT_LD");
        sample[i] = positive(v[5],"N");
        if (chi[i] < 0) throw new IOException("Negative CHI2");
        if (model.paired) {
            double x = number(v[6],"RESIDUAL_BETA"), y = number(v[7],"REFERENCE_BETA");
            cross.add(checked(x*y,x == 0 || y == 0));
            squares.add(checked(x*x,x == 0));
        } else if (!absent(v[6]) || !absent(v[7]))
            throw new IOException("Supply paired effects only for SCALE=paired");
    }

    private void finish() throws IOException {
        int n = markers.size();
        if (model.paired) {
            double x2 = squares.value(), xy = cross.value();
            double factor = checked(xy/x2,true);
            if (!(x2 > 0 && factor > 0 && Double.isFinite(factor)))
                throw new IOException("No positive paired scale for " + model.id + ". Check allele orientation and units");
            model.scale = factor;
            model.cross = xy;
            model.squares = x2;
        }
        markers.clear();
        try {
            var fit = LdscHeritability.fit(Arrays.copyOf(chi,n),Arrays.copyOf(ld,n),
                    Arrays.copyOf(weight,n),Arrays.copyOf(sample,n),model.reference,model.blocks,null,model.cutoff);
            model.panelRows = fit.rows();
            model.stepOne = fit.step1Rows();
            model.intercept = fit.intercept();
            model.interceptSe = fit.interceptStandardError();
            model.h2 = fit.h2();
            model.h2Se = fit.h2StandardError();
            model.mean = fit.meanChiSquare();
            model.lambda = fit.lambdaGc();
            model.ratio = fit.ratio();
            model.ratioSe = fit.ratioStandardError();
        } catch (ArithmeticException | IllegalArgumentException ex) {
            throw new IOException("Cannot fit " + model.id + ". " + ex.getMessage(), ex);
        }
    }
}
