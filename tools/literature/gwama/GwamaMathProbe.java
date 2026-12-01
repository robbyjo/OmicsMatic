/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
import java.io.PrintWriter;
import java.util.Locale;
import java.util.Scanner;
import org.jlinalg.meta.GwamaMath;

/** Validation-only consumer; loads the public API from the actual packaged JAR. */
class GwamaMathProbe {
    public static void main(String[] args) throws Exception {
        System.err.println("GWAMA_CODE_SOURCE="+GwamaMath.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        try (var in=new Scanner(System.in).useLocale(Locale.ROOT);var out=new PrintWriter(System.out)) {
            while(in.hasNext()) {
                String id=in.next();boolean binary=in.nextInt()!=0,random=in.nextInt()!=0;
                double lambda=in.nextDouble();int count=in.nextInt();
                if(count<1||count>100000)throw new IllegalArgumentException("Complete validation cohort capacity exceeded");
                double[] b=new double[count],se=new double[count];
                for(int i=0;i<count;i++) {
                    double first=in.nextDouble(),second=in.nextDouble();
                    b[i]=binary?Math.log(first):first;se[i]=binary?GwamaMath.logOddsStandardError(first,second):second;
                }
                var r=GwamaMath.fit(b,se,random?GwamaMath.Model.DERSIMONIAN_LAIRD:GwamaMath.Model.FIXED_EFFECT,lambda);
                double[] values={r.studies(),r.beta(),r.standardError(),r.lower95Beta(),r.upper95Beta(),r.z(),r.pValue(),r.negativeLog10P(),
                    r.q(),r.qPValue(),r.iSquared(),r.oddsRatio(),r.oddsRatioStandardError(),r.lower95OddsRatio(),r.upper95OddsRatio()};
                out.print(id);for(double value:values){out.print('\t');out.print(Double.toString(value));}out.println();
            }
        }
    }
}
