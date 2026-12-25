/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import jdistlib.*;

import static org.jlinalg.cli.AnalysisFileSupport.number;

/** Scalar designs with pwr 1.3-0 effect conventions and R uniroot stopping tolerance. */
final class PwrAnalysis {
    static final List<String> NUMERIC = List.of("sig.level","n","n1","n2","N","d","h","r","k","f","u","v","f2","w","df");
    static final Set<String> FIELDS = Set.of("id","test","power","sig.level","alternative","type",
            "n","n1","n2","N","d","h","r","k","f","u","v","f2","w","df","p1","p2","P0","P1","P","test.family","size");
    static final double TOL = 0x1.0p-13;
    private static final Set<String> COUNTS = Set.of("n","n1","n2","N","k");
    private static final List<String> SIZES = List.of("small","medium","large");
    private static final Map<String,List<String>> PARAMETERS = Map.of(
            "p", List.of("n","h"), "2p", List.of("n","h"), "2p2n", List.of("n1","n2","h"),
            "norm", List.of("n","d"), "t", List.of("n","d"), "t2n", List.of("n1","n2","d"),
            "r", List.of("n","r"), "anova", List.of("k","n","f"), "f2", List.of("u","v","f2"),
            "chisq", List.of("N","w","df"));
    private final String test, alternative, type;
    private final boolean two, less;
    private final Map<String,Double> values = new HashMap<>();

    static Map<String,Object> calculate(String test, Map<String,String> args) throws IOException {
        if (!PARAMETERS.containsKey(test)) return effect(test,args);
        return new PwrAnalysis(test,args).solve(args);
    }

    private PwrAnalysis(String test, Map<String,String> args) {
        this.test = test;
        boolean directional = !Set.of("anova","f2","chisq").contains(test);
        alternative = directional ? args.getOrDefault("alternative","two.sided") : "NA";
        type = test.equals("t") ? args.getOrDefault("type","two.sample") : "NA";
        two = alternative.equals("two.sided");
        less = alternative.equals("less");
        if (directional && !two && !less && !alternative.equals("greater"))
            throw new IllegalArgumentException("Use two.sided, less or greater");
        if (test.equals("t") && !Set.of("two.sample","one.sample","paired").contains(type))
            throw new IllegalArgumentException("Use two.sample, one.sample or paired");
        for (String name : args.keySet()) {
            if (PARAMETERS.get(test).contains(name) || name.equals("power") || name.equals("sig.level")
                    || (name.equals("alternative") && directional) || (name.equals("type") && test.equals("t"))) continue;
            throw new IllegalArgumentException("Remove unrelated field " + name);
        }
    }

    private Map<String,Object> solve(Map<String,String> args) throws IOException {
        List<String> params = new ArrayList<>(PARAMETERS.get(test));
        params.add("power");
        params.add("sig.level");
        var missing = new ArrayList<String>();
        for (String name : params) {
            String s = args.getOrDefault(name, name.equals("sig.level") ? "0.05" : "NA");
            if (s.equals("NA")) missing.add(name);
            else values.put(name,parameter(name,s));
        }
        if (missing.size() != 1)
            throw new IllegalArgumentException("Leave exactly one unknown among " + params + ". Found " + missing);
        String solved = missing.get(0);
        if (solved.equals("df")) throw new IllegalArgumentException("Supply fixed df for chisq");
        double value;
        if (solved.equals("power")) value = power();
        else {
            double[] range = bounds(solved);
            value = root(x -> {
                values.put(solved,x);
                return power() - values.get("power");
            },range[0],range[1],solved);
        }
        values.put(solved,value);
        Map<String,Object> result = new HashMap<>(values);
        result.put("alternative",alternative);
        result.put("type",type);
        result.put("solved",solved);
        result.put("value",value);
        result.put("recomputed_power",power());
        if (COUNTS.contains(solved)) {
            values.put(solved,Math.ceil(value));
            result.put("ceiling",(long) Math.ceil(value));
            result.put("ceiling_power",power());
        }
        return result;
    }

    private double parameter(String name, String s) throws IOException {
        String family = switch (name) {
            case "d" -> "t";
            case "h" -> "p";
            case "r","f2" -> name;
            case "w" -> "chisq";
            case "f" -> "anov";
            default -> null;
        };
        double x = family != null && SIZES.contains(s) ? cohen(family,s) : number(s,name);
        boolean valid = switch (name) {
            case "sig.level","power" -> x > 0 && x < 1;
            case "df" -> x > 0;
            case "f","f2","w" -> x >= 0;
            case "r" -> Math.abs(x) < 1;
            case "n" -> x >= switch (test) {
                case "r" -> 4;
                case "t","anova" -> 2;
                default -> 1;
            };
            case "n1","n2","k" -> x >= 2;
            case "N","u","v" -> x >= 1;
            default -> true;
        };
        if (!valid) throw new IllegalArgumentException("Out of range " + name + " = " + s);
        return two && family != null ? Math.abs(x) : x;
    }

    private double[] bounds(String name) {
        double eps = 1e-10;
        return switch (name) {
            case "sig.level" -> new double[]{eps,1-eps};
            case "n" -> new double[]{(test.equals("r") ? 4 : test.equals("norm") ? 1 : 2) + eps,1e9};
            case "n1","n2" -> new double[]{2+eps,1e9};
            case "N","v" -> new double[]{1+eps,1e9};
            case "k" -> new double[]{2+eps,100};
            case "u" -> new double[]{1+eps,100};
            case "r" -> new double[]{two ? eps : -1+eps,1-eps};
            case "d","h" -> two ? new double[]{test.startsWith("t") ? 1e-7 : eps,10}
                    : less ? new double[]{-10,5} : new double[]{-5,10};
            case "f","f2" -> new double[]{1e-7,1e7};
            case "w" -> new double[]{eps,1e9};
            default -> throw new IllegalArgumentException("Cannot solve " + name);
        };
    }

    private double power() {
        double alpha = values.get("sig.level"), n = values.getOrDefault("n",0.0);
        double tail = two ? alpha/2 : alpha;
        double p = switch (test) {
            case "p","2p","2p2n","norm" -> {
                double eff = values.get(test.equals("norm") ? "d" : "h");
                double size = switch (test) {
                    case "2p" -> n/2;
                    case "2p2n" -> 1/(1/values.get("n1") + 1/values.get("n2"));
                    default -> n;
                };
                double shift = (less ? -eff : eff)*Math.sqrt(size);
                double cut = Normal.quantile(tail,0,1,false,false);
                yield phi(shift-cut) + (two ? phi(-shift-cut) : 0);
            }
            case "t","t2n" -> {
                double df, scale;
                if (test.equals("t")) {
                    int groups = type.equals("two.sample") ? 2 : 1;
                    df = (n-1)*groups;
                    scale = Math.sqrt(n/groups);
                } else {
                    double a = values.get("n1"), b = values.get("n2");
                    df = a+b-2;
                    scale = 1/Math.sqrt(1/a+1/b);
                }
                double cut = T.quantile(tail,df,false,false);
                double delta = scale*values.get("d");
                if (less) yield NonCentralT.cumulative(-cut,df,delta,true,false);
                yield NonCentralT.cumulative(cut,df,delta,false,false)
                        + (two ? NonCentralT.cumulative(-cut,df,delta,true,false) : 0);
            }
            case "r" -> {
                double r = values.get("r") * (less ? -1 : 1);
                double t = T.quantile(tail,n-2,false,false);
                double critical = atanh(Math.sqrt(t*t/(t*t+n-2)));
                double z = atanh(r)+r/(2*(n-1)), scale = Math.sqrt(n-3);
                yield phi((z-critical)*scale) + (two ? phi((-z-critical)*scale) : 0);
            }
            case "chisq" -> {
                double df = values.get("df"), w = values.get("w");
                double cut = ChiSquare.quantile(alpha,df,false,false), lambda = values.get("N")*w*w;
                // A shifted normal coordinate alone exceeds the radius with probability
                // rounding to one. Avoid extreme noncentral series at the upper root limit.
                yield Math.sqrt(lambda) > Math.sqrt(cut)+10 && df >= 1 ? 1
                        : NonCentralChiSquare.cumulative(cut,df,lambda,false,false);
            }
            case "anova" -> {
                double k = values.get("k"), f = values.get("f");
                yield fPower(alpha,k-1,(n-1)*k,k*n*f*f);
            }
            case "f2" -> {
                double u = values.get("u"), v = values.get("v");
                yield fPower(alpha,u,v,(u+v+1)*values.get("f2"));
            }
            default -> throw new IllegalStateException(test);
        };
        if (!Double.isFinite(p) || p < -1e-12 || p > 1+1e-12)
            throw new ArithmeticException("Unstable probability. Check parameters and use a less extreme design");
        return Math.max(0, Math.min(1,p));
    }

    private static double phi(double x) { return Normal.cumulative(x,0,1,true,false); }
    private static double atanh(double x) { return (Math.log1p(x)-Math.log1p(-x))/2; }

    private static double fPower(double alpha, double u, double v, double lambda) {
        double cut = F.quantile(alpha,u,v,false,false);
        // Chi-square upper bound for the random denominator, with tail exp(-45).
        // If even this enlarged cutoff is >10 SD below the shifted coordinate,
        // the upper tail rounds to one, including large inverse-search endpoints.
        double limit = 1 + 2*Math.sqrt(45/v) + 90/v;
        if (Math.sqrt(lambda) > Math.sqrt(cut*u*limit)+10) return 1;
        return NonCentralF.cumulative(cut,u,v,lambda,false,false);
    }

    /** Bracketed Brent interpolation with the absolute tolerance used by R's uniroot. */
    private static double root(DoubleUnaryOperator fn, double a, double b, String name) {
        double fa = fn.applyAsDouble(a), fb = fn.applyAsDouble(b);
        if (fa == 0) return a;
        if (fb == 0) return b;
        if ((fa > 0) == (fb > 0))
            throw new IllegalArgumentException("Cannot bracket " + name + " in [" + a + ", " + b
                    + "]. Check the target power, alternative and fixed inputs");
        double c = a, fc = fa;
        for (int iter = 0; iter < 1000; iter++) {
            double previous = b-a;
            if (Math.abs(fc) < Math.abs(fb)) {
                a = b; fa = fb;
                b = c; fb = fc;
                c = a; fc = fa;
            }
            double tol = 2*Math.ulp(1.0)*Math.abs(b) + TOL/2;
            double step = (c-b)/2;
            if (Math.abs(step) <= tol || fb == 0) return b;
            if (Math.abs(previous) >= tol && Math.abs(fa) > Math.abs(fb)) {
                double s = fb/fa, p, q;
                if (a == c) {
                    p = 2*step*s;
                    q = 1-s;
                } else {
                    double t = fa/fc, r = fb/fc;
                    p = s*(2*step*t*(t-r) - (b-a)*(r-1));
                    q = (t-1)*(r-1)*(s-1);
                }
                if (p > 0) q = -q;
                else p = -p;
                if (2*p < 3*step*q - Math.abs(tol*q) && 2*p < Math.abs(previous*q)) step = p/q;
            }
            a = b; fa = fb;
            b += Math.abs(step) < tol ? Math.copySign(tol,step) : step;
            fb = fn.applyAsDouble(b);
            if ((fb > 0) == (fc > 0)) { c = a; fc = fa; }
        }
        throw new ArithmeticException("No convergence solving " + name);
    }

    private static Map<String,Object> effect(String test, Map<String,String> args) throws IOException {
        var required = switch (test) {
            case "ES.h" -> Set.of("p1","p2");
            case "ES.w1" -> Set.of("P0","P1");
            case "ES.w2" -> Set.of("P");
            case "cohen.ES" -> Set.of("test.family","size");
            default -> throw new IllegalArgumentException("Unknown test " + test + ". See pwr --help");
        };
        if (!args.keySet().equals(required)) throw new IllegalArgumentException("Supply only " + required);
        double value = switch (test) {
            case "ES.h" -> 2*(Math.asin(Math.sqrt(prob(args.get("p1"))))-Math.asin(Math.sqrt(prob(args.get("p2")))));
            case "ES.w1" -> {
                double[] expected = vector(args.get("P0")), observed = vector(args.get("P1"));
                if (expected.length != observed.length) throw new IllegalArgumentException("P0 and P1 must have equal length");
                checkTotal(expected);
                checkTotal(observed);
                double sum = 0;
                for (int i = 0; i < expected.length; i++) sum += contribution(expected[i],observed[i]);
                yield Math.sqrt(sum);
            }
            case "ES.w2" -> independence(args.get("P"));
            default -> cohen(args.get("test.family"),args.get("size"));
        };
        if (!Double.isFinite(value)) throw new ArithmeticException("Non-finite effect. Check expected probabilities");
        return Map.of("solved","effect.size","value",value);
    }

    private static double cohen(String family, String size) {
        int i = SIZES.indexOf(size);
        if (i < 0) throw new IllegalArgumentException("Use size small, medium or large");
        double[] sizes = switch (family) {
            case "p","t" -> new double[]{.2,.5,.8};
            case "r","chisq" -> new double[]{.1,.3,.5};
            case "anov" -> new double[]{.1,.25,.4};
            case "f2" -> new double[]{.02,.15,.35};
            default -> throw new IllegalArgumentException("Unknown Cohen family " + family);
        };
        return sizes[i];
    }

    private static double prob(String s) throws IOException {
        double p = number(s,"probability");
        if (p < 0 || p > 1) throw new IllegalArgumentException("Probabilities must be in [0,1]");
        return p;
    }

    private static double[] vector(String s) throws IOException {
        String[] items = s.split(",",-1);
        if (items.length < 2) throw new IllegalArgumentException("Supply at least two comma-separated probabilities");
        double[] v = new double[items.length];
        for (int i = 0; i < v.length; i++) v[i] = prob(items[i]);
        return v;
    }

    private static void checkTotal(double[] values) {
        if (Math.abs(Arrays.stream(values).sum()-1) > 1e-10)
            throw new IllegalArgumentException("Probabilities must sum to one");
    }

    private static double contribution(double expected, double observed) {
        if (!(expected > 0)) throw new IllegalArgumentException("Expected probabilities must be positive");
        double d = observed-expected;
        return d*d/expected;
    }

    private static double independence(String s) throws IOException {
        String[] rows = s.split(";",-1);
        if (rows.length < 2) throw new IllegalArgumentException("Supply at least two rows separated by semicolons");
        double[][] data = new double[rows.length][];
        double[] sums = new double[rows.length];
        for (int i = 0; i < rows.length; i++) {
            data[i] = vector(rows[i]);
            if (data[i].length != data[0].length) throw new IllegalArgumentException("P must be rectangular");
            sums[i] = Arrays.stream(data[i]).sum();
        }
        checkTotal(sums);
        double sum = 0;
        for (int j = 0; j < data[0].length; j++) {
            double column = 0;
            for (double[] row : data) column += row[j];
            for (int i = 0; i < rows.length; i++) sum += contribution(sums[i]*column,data[i][j]);
        }
        return Math.sqrt(sum);
    }
}
