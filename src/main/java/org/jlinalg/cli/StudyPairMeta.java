/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import static org.jlinalg.cli.StudyStatsTable.emit;

/** Independent, two-cohort inverse variance pooling with one residual contrast. */
final class StudyPairMeta {
    private StudyPairMeta() {}

    static void run(StudyStatsTable t, Path dir, List<String> warnings) throws IOException {
        if (!t.options().containsKey("id")) throw new IOException("Use --id for the distinct cohort names within each contrast");
        warnings.add("Check allele alignment, effect units and cohort independence. Two estimates provide very little information about heterogeneity.");
        try (var out=t.writer(dir,"results.tsv","model","effect","se","z","p","lower","upper","tau2","q","q_p")) {
            for (var group : t.groups().entrySet()) {
                var key=group.getKey();
                int[] ix=group.getValue();
                if (ix.length!=2) throw new IOException("Expected two independent estimates for each contrast. Check "+key);
                double[] y=t.slice(0,ix), se=t.slice(1,ix);
                double a=se[0]*se[0], b=se[1]*se[1], diff=y[0]-y[1];
                if (!(se[0]>0 && se[1]>0 && a>0 && b>0 && Double.isFinite(a+b) && Double.isFinite(diff*diff)))
                    throw new IOException("Supply positive standard errors and rescale extreme estimates");
                // The restricted likelihood depends only on y1-y2, with variance a+b+2*tau².
                double reml=Math.max(0,(diff*diff-(a+b))/2);
                double q=diff*diff/(a+b);
                for (String model : List.of("fixed","reml")) {
                    double tau2=model.equals("fixed") ? 0 : reml;
                    double v1=a+tau2,v2=b+tau2;
                    double w=v1/(v1+v2);
                    double beta=v1<=v2 ? y[0]-w*diff : y[1]+(v2/(v1+v2))*diff;
                    double error=Math.sqrt(Math.min(v1,v2)*(Math.max(v1,v2)/(v1+v2)));
                    double z=beta/error, half=1.959963984540054*error;
                    if (!(error>0 && Double.isFinite(z) && Double.isFinite(q) && Double.isFinite(Math.abs(beta)+half)))
                        throw new IOException("Unstable estimates. Check effect and standard error scales");
                    emit(out,key,model,beta,error,z,2*Normal.cumulative(-Math.abs(z),0,1,true,false),
                            beta-half,beta+half,tau2,q,ChiSquare.cumulative(q,1,false,false));
                }
            }
        }
    }
}
