/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.*;
import java.util.concurrent.CancellationException;
import static java.math.BigInteger.ONE;
import static java.math.BigInteger.ZERO;

/**
 * Two-sided fixed-margin Fisher–Freeman–Halton probabilities.
 * Assigning a column x has multiplicity product_i choose(remaining[i], x[i]).
 * Multiplying these factors gives product(row!)/product(cell!). All complete
 * allocations share the denominator N!/product(column!).
 */
public final class FisherTables {
    private FisherTables() {}
    public static final int MAX_DIMENSION=128, MAX_TOTAL=100_000;
    public static final int DEFAULT_WORK=10_000_000;

    /** The tail includes all exact ties. */
    public record Result(BigInteger tail, BigInteger observed, BigInteger denominator,
                         long work, int states, long collapsed) {
        public double probability() {return ratio(tail,denominator);}
        public double logProbability() {return logFraction(tail,denominator);}
        public double observedProbability() {return ratio(observed,denominator);}
        public double logObservedProbability() {return logFraction(observed,denominator);}
    }

    /** Exhaustion never returns a partial probability. */
    public static final class Limit extends RuntimeException {
        private static final long serialVersionUID=1L;
        private Limit(String message) {super(message);}
    }

    private static double ratio(BigInteger a,BigInteger b) {
        return new BigDecimal(a).divide(new BigDecimal(b),MathContext.DECIMAL128).doubleValue();
    }

    private static double logFraction(BigInteger a,BigInteger b) {
        if (a.equals(b)) return 0;
        if (a.shiftLeft(1).compareTo(b)>0) return Math.log1p(-ratio(b.subtract(a),b));
        int shift=b.bitLength()-a.bitLength();
        return Math.log(ratio(a.shiftLeft(shift),b))-shift*Math.log(2.0);
    }

    /**
     * Two-sided 2-by-2 Fisher test with the R probability ordering tolerance.
     * Rows are (a,b) and (c,d). A constant outcome has only one possible table.
     */
    public static Result fisherTwoSidedR(int a, int b, int c, int d) {
        if (Math.min(Math.min(a, b), Math.min(c, d)) < 0 || (long) a + b + c + d > MAX_TOTAL)
            throw new IllegalArgumentException("Use nonnegative counts with total at most " + MAX_TOTAL);
        int first = a + b, second = c + d, positives = a + c;
        if (first == 0 || second == 0)
            throw new IllegalArgumentException("Both samples must be nonempty");
        var network = new Network(new int[]{positives, b + d}, DEFAULT_WORK);
        BigInteger observed = network.choose(first, a).multiply(network.choose(second, c));
        // Inclusive probability <= observed * (1 + 1e-7), evaluated on integer weights.
        BigInteger limit = observed.add(observed.divide(BigInteger.valueOf(10_000_000)));
        BigInteger tail = network.binary(first, second, positives, limit);
        return new Result(tail, observed, network.ways[0], network.work, 0, 0);
    }

    /** Ignore redundant zero margins. Require two nonempty rows and columns. */
    public static Result test(int[][] table,long maxWork) {
        if (table==null || table.length<2 || table[0]==null || table[0].length<2 || maxWork<1)
            throw new IllegalArgumentException("Supply a rectangular table of at least 2 by 2 and positive work limit");
        if (table.length>MAX_DIMENSION || table[0].length>MAX_DIMENSION)
            throw new Limit("Each dimension must be at most "+MAX_DIMENSION);
        var rows=new int[table.length];
        var cols=new int[table[0].length];
        int total=0;
        for (int i=0;i<rows.length;i++) {
            if (table[i]==null || table[i].length!=cols.length)
                throw new IllegalArgumentException("Unequal row lengths");
            for (int j=0;j<cols.length;j++) {
                int v=table[i][j];
                if (v<0) throw new IllegalArgumentException("Counts must be nonnegative");
                if (v>MAX_TOTAL-total) throw new Limit("Total exceeds "+MAX_TOTAL);
                total+=v;
                rows[i]+=v;
                cols[j]+=v;
            }
        }
        int nr=positive(rows), nc=positive(cols);
        if (nr<2 || nc<2) throw new IllegalArgumentException("Require at least two positive margins per axis");
        // Minimize the number of coordinates at a network node.
        boolean transpose=nr>nc;
        int[] capacities=transpose?cols:rows;
        int[] steps=Arrays.stream(transpose?rows:cols).filter(x->x!=0).sorted().toArray();
        var solver=new Network(steps,maxWork);
        BigInteger observed=ONE;
        for (int i=0;i<capacities.length;i++) {
            int left=capacities[i];
            for (int j=0;j<(transpose?rows:cols).length;j++) {
                int x=transpose?table[j][i]:table[i][j];
                observed=observed.multiply(solver.choose(left,x));
                left-=x;
            }
        }
        int[] start=Arrays.stream(capacities).filter(x->x>0).sorted().toArray();
        BigInteger tail;
        if (nr==2 && nc==2) tail=solver.binary(start[0],start[1],steps[0],observed);
        else tail=solver.tail(solver.build(0,new Margin(start)),observed);
        if (tail.compareTo(observed)<0 || tail.compareTo(solver.ways[0])>0)
            throw new ArithmeticException("Inconsistent exact table weights");
        return new Result(tail,observed,solver.ways[0],solver.work,solver.graph.size(),solver.collapsed);
    }

    private static int positive(int[] a) {
        int count=0;
        for (int x:a) if (x>0) count++;
        return count;
    }

    // Remaining total determines the step uniquely since all column totals are positive.
    private record Margin(int[] r) {
        @Override public int hashCode() {return Arrays.hashCode(r);}
        @Override public boolean equals(Object o) {return o instanceof Margin m && Arrays.equals(r,m.r);}
    }
    private record Branch(Margin next, BigInteger weight) {}
    private record Node(BigInteger total,BigInteger min,BigInteger max,List<Branch> branches) {}

    private static final class Network {
        private static final long CACHE_BYTES=96L<<20;
        final int[] steps;
        final long limit;
        final BigInteger[] ways;
        final Map<Margin,Node> graph=new HashMap<>();
        long work, bytes, collapsed;

        Network(int[] steps,long limit) {
            this.steps=steps;
            this.limit=limit;
            ways=new BigInteger[steps.length];
            int n=0;
            BigInteger sum=ONE;
            for (int i=steps.length-1;i>=0;i--) {
                n+=steps[i];
                sum=sum.multiply(choose(n,steps[i]));
                ways[i]=sum;
            }
        }

        private void spend() {
            if (++work>limit) throw new Limit("Exceeded "+limit+" work units. Increase --max-work if feasible");
            if ((work&4095)==0 && Thread.currentThread().isInterrupted())
                throw new CancellationException("Interrupted exact table test");
        }
        private void reserve(long size) {
            bytes+=size;
            if (bytes>CACHE_BYTES) throw new Limit("Estimated exact table cache exceeds 96 MiB");
        }

        BigInteger choose(int n,int k) {
            k=Math.min(k,n-k);
            BigInteger v=ONE;
            for (int j=1;j<=k;j++) {
                spend();
                v=v.multiply(BigInteger.valueOf(n-j+1)).divide(BigInteger.valueOf(j));
            }
            return v;
        }

        // Adjacent allocations avoid recomputing two large binomial coefficients at each step.
        BigInteger binary(int a,int b,int c,BigInteger threshold) {
            int lo=Math.max(0,c-b), hi=Math.min(c,a);
            BigInteger w=choose(a,lo).multiply(choose(b,c-lo)), result=ZERO;
            for (int i=lo;i<=hi;i++) {
                spend();
                if (w.compareTo(threshold)<=0) result=result.add(w);
                if (i<hi) w=w.multiply(BigInteger.valueOf((long)(a-i)*(c-i)))
                        .divide(BigInteger.valueOf((long)(i+1)*(b-c+i+1)));
            }
            return result;
        }

        Node build(int step,Margin m) {
            Node saved=graph.get(m);
            if (saved!=null) return saved;
            reserve(320L+4L*m.r.length+ways[step].bitLength()/4L);
            var edges=new ArrayList<Branch>();
            BigInteger min=null,max=ZERO;
            if (step==steps.length-1) {
                min=max=ONE;
            } else {
                int[] suffix=new int[m.r.length+1];
                for (int i=m.r.length-1;i>=0;i--) suffix[i]=suffix[i+1]+m.r[i];
                allocate(m.r,suffix,new int[m.r.length],0,steps[step],ONE,edges);
                for (Branch b:edges) {
                    Node next=build(step+1,b.next);
                    BigInteger lower=next.min.multiply(b.weight);
                    min=min==null?lower:min.min(lower);
                    max=max.max(next.max.multiply(b.weight));
                }
            }
            Node node=new Node(ways[step],min,max,edges);
            graph.put(m,node);
            return node;
        }

        // Sorting residual row totals shares suffixes. Retain each labelled allocation
        // as its own branch, including those leading to an identical sorted state.
        private void allocate(int[] r,int[] suffix,int[] left,int i,int need,
                              BigInteger factor,List<Branch> edges) {
            int low=Math.max(0,need-suffix[i+1]), high=Math.min(need,r[i]);
            BigInteger bin=choose(r[i],low);
            for (int x=low;x<=high;x++) {
                spend();
                left[i]=r[i]-x;
                BigInteger w=factor.multiply(bin);
                if (i+1<r.length) allocate(r,suffix,left,i+1,need-x,w,edges);
                else {
                    reserve(192L+4L*r.length+w.bitLength()/8L);
                    int[] sorted=left.clone();
                    Arrays.sort(sorted);
                    edges.add(new Branch(new Margin(sorted),w));
                }
                if (x<high) bin=bin.multiply(BigInteger.valueOf(r[i]-x)).divide(BigInteger.valueOf(x+1));
            }
        }

        // For a positive integer branch weight w, w*z <= limit iff z <= floor(limit/w).
        // Compare against the tightest attainable bounds before expanding the suffix.
        BigInteger tail(Node node,BigInteger threshold) {
            if (threshold.compareTo(node.min)<0) {collapsed++; return ZERO;}
            if (threshold.compareTo(node.max)>=0) {collapsed++; return node.total;}
            BigInteger sum=ZERO;
            for (Branch b:node.branches) {
                spend();
                Node child=graph.get(b.next);
                BigInteger mass=tail(child,threshold.divide(b.weight));
                if (mass.signum()!=0) sum=sum.add(b.weight.multiply(mass));
            }
            return sum;
        }
    }
}
