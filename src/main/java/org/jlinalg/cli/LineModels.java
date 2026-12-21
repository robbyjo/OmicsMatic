/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/**
 * Bivariate fixed-direction models after M. Pirinen's linemodels 0.4.0,
 * R/linemodels.R at f0da5ae07e85ced0be72e0a116ab63471defb384.
 */
final class LineModels {
    private LineModels() {}
    record Observation(String trait,double x,double sx,double y,double sy) {}
    record Model(String name,double scale,double slope,double cor,double prior) {}
    record Stage(String name,double[] scales,double[] weights,double likelihood,int iterations,String reason) {}
    record Result(List<Stage> steps,double[] priors,double[][] posterior,double[][] fitted) {}
    private record Membership(double ll,double[][] probabilities) {}
    private static final double LOG_2_PI=Math.log(2*Math.PI);

    // Rotate the equicorrelated prior from the diagonal to (1,slope).
    // Eigenvalues along and perpendicular to the line are 1+cor and 1-cor.
    record Shape(double xx,double xy,double yy) {}
    static Shape shape(double slope,double cor) {
        double h=Math.hypot(1,slope);
        double x=1/h,y=Double.isInfinite(slope)?Math.copySign(1,slope):slope/h;
        double a=1-cor+2*cor*x*x,b=2*cor*x*y,d=1-cor+2*cor*y*y;
        double norm=Math.max(a,d);
        return new Shape(a/norm,b/norm,d/norm);
    }

    static double logDensity(Observation row,Shape shape,double scale,double errorCor) {
        double v=scale*scale;
        double a=row.sx*row.sx+v*shape.xx;
        double b=errorCor*row.sx*row.sy+v*shape.xy;
        double d=row.sy*row.sy+v*shape.yy;
        double l11=Math.sqrt(a),l21=b/l11,l22=Math.sqrt(d-l21*l21);
        double x=row.x/l11,y=(row.y-l21*x)/l22;
        return -LOG_2_PI-Math.log(l11)-Math.log(l22)-.5*(x*x+y*y);
    }

    private static double[] normal(double[] values) throws IOException {
        double total=Arrays.stream(values).sum();
        if (!(total>0) || !Double.isFinite(total))
            throw new IOException("Provide nonnegative prior weights with a positive finite sum");
        double[] p=values.clone();
        for (int k=0;k<p.length;k++) p[k]/=total;
        return p;
    }

    private static Membership evaluate(Observation[] data,Shape[] shapes,double[] scales,double[] weights,
                                        double errorCor) throws IOException {
        double[] prior=normal(weights);
        double[][] pp=new double[data.length][prior.length];
        double ll=0,carry=0;
        for (int i=0;i<data.length;i++) {
            double[] p=pp[i];
            double largest=Double.NEGATIVE_INFINITY;
            for (int k=0;k<p.length;k++) {
                double density=logDensity(data[i],shapes[k],scales[k],errorCor);
                if (!Double.isFinite(density))
                    throw new IOException("Nonfinite likelihood at "+data[i].trait+". Check scales and measurement covariance");
                p[k]=Math.log(prior[k])+density;
                largest=Math.max(largest,p[k]);
            }
            double total=0;
            for (int k=0;k<p.length;k++) total+=(p[k]=Math.exp(p[k]-largest));
            for (int k=0;k<p.length;k++) p[k]/=total;
            double increment=largest+Math.log(total)-carry;
            double next=ll+increment;
            carry=(next-ll)-increment;
            ll=next;
        }
        if (!Double.isFinite(ll)) throw new IOException("Nonfinite total log likelihood. Check input units");
        return new Membership(ll,pp);
    }

    // Negative conditional expectation in model-major order.
    private static double objective(double[] parameters,Observation[] data,Shape[] shapes,
                                    double[][] post,double errorCor) {
        double sum=0,carry=0;
        for (int k=0;k<shapes.length;k++) {
            double scale=Math.exp(parameters.length==1?parameters[0]:parameters[k]);
            if (!(scale>0) || !Double.isFinite(scale)) return Double.POSITIVE_INFINITY;
            for (int i=0;i<data.length;i++) {
                double term=-post[i][k]*logDensity(data[i],shapes[k],scale,errorCor)-carry;
                double next=sum+term;
                carry=(next-sum)-term;
                sum=next;
            }
        }
        return sum;
    }

    private static Stage optimize(Observation[] data,Shape[] shapes,double errorCor,Stage previous,
                                  boolean shared,int limit,List<String> warnings) throws IOException {
        String name=shared?"shared":"separate";
        double[] scales=previous.scales.clone(),weights=normal(previous.weights);
        if (shared) Arrays.fill(scales,Arrays.stream(scales).average().orElseThrow());
        Membership current=evaluate(data,shapes,scales,weights,errorCor);
        for (int step=1;step<=limit;step++) {
            double[][] pr=current.probabilities;
            double[] w=new double[weights.length];
            for (double[] row:pr) for (int k=0;k<w.length;k++) w[k]+=row[k];
            for (int k=0;k<w.length;k++) w[k]/=pr.length;
            double[] start=new double[shared?1:scales.length];
            for (int k=0;k<start.length;k++) start[k]=Math.log(scales[k]);
            double[] par=LineModelsOptim.minimize(start,x->objective(x,data,shapes,pr,errorCor),warnings);
            double[] candidate=new double[scales.length];
            for (int k=0;k<candidate.length;k++) candidate[k]=Math.exp(par[shared?0:k]);
            Membership update=evaluate(data,shapes,candidate,w,errorCor);
            double gain=update.ll-current.ll;
            // Reject both proposed weights and scales if likelihood did not increase.
            if (gain<=0) return new Stage(name,scales,weights,current.ll,step,"no-improvement");
            boolean unchanged=Arrays.equals(candidate,scales);
            current=update;
            scales=candidate;
            weights=w;
            if (unchanged || gain<.001)
                return new Stage(name,scales,weights,current.ll,step,unchanged?"unchanged":"likelihood");
        }
        throw new IOException("LineModels "+name+" scale fit did not converge. Check model choices or increase --max-iterations");
    }

    static Result fit(List<Observation> rows,List<Model> models,String mode,boolean ukb,
                      double errorCor,int limit,List<String> warnings) throws IOException {
        if (!Set.of("fixed","shared","separate","two-stage").contains(mode))
            throw new IOException("Set --scales to fixed, shared, separate or two-stage");
        if (!Double.isFinite(errorCor) || Math.abs(errorCor)>=1 || limit<=0)
            throw new IOException("Set a positive iteration limit and measurement correlation strictly between -1 and 1");
        Observation[] training=training(rows,ukb);
        if (training.length<(mode.equals("fixed")?1:2))
            throw new VariantScoreAnalysis.Unavailable("Insufficient training rows. Check cohort labels and filtering");
        var names=new HashSet<String>();
        int size=models.size();
        if (size<2) throw new IOException("Provide at least two competing models");
        double[] scales=new double[size],weights=new double[size];
        Shape[] shapes=new Shape[size];
        for (int k=0;k<size;k++) {
            Model m=models.get(k);
            if (!names.add(m.name) || m.name.equals("uncategorized"))
                throw new IOException("Model names must be unique and cannot be uncategorized");
            if (!Double.isFinite(m.prior) || m.prior<0 || !Double.isFinite(m.cor) || m.cor<0 || m.cor>1
                    || Double.isNaN(m.slope) || !Double.isFinite(m.scale) || m.scale<0
                    || m.scale==0 && !mode.equals("fixed"))
                throw new IOException("Check "+m.name+". Use correlation in [0,1], nonnegative prior and positive fitted scale");
            scales[k]=m.scale;
            weights[k]=m.prior;
            shapes[k]=shape(m.slope,m.cor);
        }
        double[] priors=normal(weights);
        var steps=new ArrayList<Stage>();
        Stage stage=new Stage("initial",scales,priors,evaluate(training,shapes,scales,priors,errorCor).ll,0,"given");
        steps.add(stage);
        if (mode.equals("shared") || mode.equals("two-stage")) {
            stage=optimize(training,shapes,errorCor,stage,true,limit,warnings);
            steps.add(stage);
        }
        if (mode.equals("separate") || mode.equals("two-stage")) {
            stage=optimize(training,shapes,errorCor,stage,false,limit,warnings);
            steps.add(stage);
        }
        Observation[] all=rows.toArray(Observation[]::new);
        return new Result(steps,priors,evaluate(all,shapes,stage.scales,priors,errorCor).probabilities,
                evaluate(all,shapes,stage.scales,stage.weights,errorCor).probabilities);
    }

    static Observation[] training(List<Observation> rows,boolean ukb) {
        return rows.stream().filter(r->!ukb || !r.trait.startsWith("FinnGen:")).toArray(Observation[]::new);
    }

    static List<Model> studyModels(List<Observation> rows,boolean ukb,boolean x) throws IOException {
        Observation[] data=training(rows,ukb);
        if (data.length<2) throw new VariantScoreAnalysis.Unavailable("Provide at least two training traits per region");
        double mx=Arrays.stream(data).mapToDouble(Observation::x).average().orElseThrow();
        double my=Arrays.stream(data).mapToDouble(Observation::y).average().orElseThrow();
        double vx=0,vy=0;
        for (var r:data) {
            vx+=(r.x-mx)*(r.x-mx);
            vy+=(r.y-my)*(r.y-my);
        }
        double scale=Math.sqrt(Math.max(vx,vy)/(data.length-1));
        if (!(scale>0) || !Double.isFinite(scale))
            throw new IOException("The initial regional scale is invalid. Check heritability variation across traits");
        return List.of(new Model("F-XCI",scale,x?2:1,.999,1.0/3),
                new Model("E-XCI",scale,x?1.75:.875,.999,1.0/3),
                new Model("N-XCI",scale,x?.5:.25,.999,1.0/3));
    }
}
