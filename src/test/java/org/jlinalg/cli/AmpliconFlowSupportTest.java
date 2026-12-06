/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.optim.MaxIter;
import org.apache.commons.math3.optim.linear.*;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AmpliconFlowSupportTest {
    @TempDir Path root;

    @Test void directedWalkSupportAgreesWithIndependentPerEdgeLinearPrograms() throws Exception {
        Random rng=new Random(1602);
        int yes=0,no=0;
        for(int test=0;test<45;test++) {
            int n=1+rng.nextInt(6),m=1+rng.nextInt(15),size=n+m;
            var edges=new StringBuilder("edge\tc\tobserved\n");
            var rows=new StringBuilder("constraint\tedge\tcoefficient\n");
            double[][] a=new double[2*n][size];
            for(int i=0;i<size;i++) edges.append(i<n?"S"+(i+1):"J"+(i-n+1)).append("\t1\t0\n");
            for(int r=0;r<2*n;r++) a[r][r/2]=1;
            for(int j=n;j<size;j++) {
                int ends=rng.nextInt(3);
                for(int k=0;k<ends;k++) a[rng.nextInt(2*n)][j]--;
            }
            var common=new ArrayList<LinearConstraint>();
            for(int r=0;r<2*n;r++) {
                common.add(new LinearConstraint(a[r],Relationship.EQ,0));
                for(int j=0;j<size;j++) if(a[r][j]!=0)
                    rows.append("R").append(r+1).append('\t').append(j<n?"S"+(j+1):"J"+(j-n+1))
                            .append('\t').append(a[r][j]).append('\n');
            }
            Path edge=Files.writeString(root.resolve("edges"),edges),balance=Files.writeString(root.resolve("balance"),rows);
            var model=AmpliconFlow.load(Map.of("edges",edge.toString(),"balance",balance.toString()));
            boolean[] support=AmpliconFlowSupport.identify(model);
            for(int j=0;j<size;j++) {
                double[] one=new double[size];one[j]=1;
                var lp=new ArrayList<>(common);
                lp.add(new LinearConstraint(one,Relationship.GEQ,1));
                boolean possible=true;
                try {
                    new SimplexSolver().optimize(new MaxIter(1000),new LinearConstraintSet(lp),
                            new LinearObjectiveFunction(new double[size],0),GoalType.MINIMIZE,new NonNegativeConstraint(true));
                } catch(NoFeasibleSolutionException e) {possible=false;}
                assertEquals(possible,support[j],"graph "+test+", "+model.labels.get(j));
                if(possible) yes++;else no++;
            }
        }
        assertTrue(yes>100 && no>100);
    }
}
