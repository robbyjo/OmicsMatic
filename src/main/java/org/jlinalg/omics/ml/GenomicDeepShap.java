/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Dinucleotide traversal follows deeplift0.6.13.0, Copyright (c) 2018 Kundaje Lab (MIT).
 * See org/jlinalg/omics/deepshap/LICENSE-deeplift.txt.
 */
package org.jlinalg.omics.ml;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Native genomic preparation, hypothetical-score projection and equal-model averaging.
 * Neural-network multipliers remain an original upstream DeepExplainer operation.
 */
public final class GenomicDeepShap {
    private GenomicDeepShap() { }
    public static final class Sequences {
        private final List<String> labels;
        private final byte[][] tokens;
        private final int length;
        private final long unknown;
        private Sequences(List<String> labels, List<byte[]> rows) {
            this.labels=List.copyOf(labels);tokens=rows.toArray(byte[][]::new);length=tokens[0].length;
            long count=0;for(byte[] row:tokens)for(byte value:row)if(value==4)count++;unknown=count;
        }
        public List<String> labels(){return labels;}
        public int rows(){return tokens.length;}
        public int length(){return length;}
        public long unknownBases(){return unknown;}
        public byte[] row(int i){return tokens[i].clone();}
        public void writeTokens(Path file)throws IOException {
            try(var out=new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW))){for(byte[] row:tokens){interrupted();out.write(row);}}
        }
        /** A new RandomState is seeded per sequence; each draw recreates the original outgoing lists. */
        public void writeReferences(Path file,int count,long seed,long maximumCells)throws IOException {
            capacity(Math.multiplyExact(Math.multiplyExact((long)rows(),length),count),maximumCells,"complete reference population");
            try(var out=new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW))){for(byte[] row:tokens)for(byte[] ref:shuffle(row,count,seed,maximumCells)){interrupted();out.write(ref);}}
        }
    }

    public static Sequences readFasta(Path path,long maximumBytes,int maximumRows,int maximumLength)throws IOException {
        if(maximumBytes<1||maximumRows<1||maximumLength<1)throw new IOException("Positive complete FASTA capacities required");
        var labels=new ArrayList<String>();var rows=new ArrayList<byte[]>();String label=null;var sequence=new ByteArrayOutputStream();
        try(var bytes=new LimitedInput(Files.newInputStream(path),maximumBytes);var reader=new BufferedReader(new InputStreamReader(bytes,StandardCharsets.UTF_8.newDecoder()))) {
            String line;
            while((line=reader.readLine())!=null) {
                interrupted();
                if(line.startsWith(">")) {
                    if(label!=null)add(labels,rows,label,sequence.toByteArray(),maximumRows);
                    label=line.substring(1);if(label.isEmpty()||label.codePoints().anyMatch(c->c<32||c==127))throw new IOException("Nonempty literal FASTA header without control characters required");sequence.reset();
                }else {
                    if(line.isEmpty())continue;
                    if(label==null)throw new IOException("FASTA sequence precedes its header");
                    if((long)sequence.size()+line.length()>maximumLength)throw new IOException("Complete sequence length exceeds capacity; no trimming or prefix");
                    for(int i=0;i<line.length();i++)sequence.write(token(line.charAt(i)));
                }
            }
        }
        if(label!=null)add(labels,rows,label,sequence.toByteArray(),maximumRows);
        if(rows.isEmpty())throw new IOException("Complete nonempty FASTA required");return new Sequences(labels,rows);
    }
    private static void add(List<String> labels,List<byte[]> rows,String label,byte[] sequence,int maximum)throws IOException {
        if(sequence.length==0||rows.size()>=maximum)throw new IOException("Empty sequence or complete row capacity exceeded; no row removed");
        if(!rows.isEmpty()&&sequence.length!=rows.get(0).length)throw new IOException("Every original sequence must have the same complete model length; no trimming/padding");
        labels.add(label);rows.add(sequence);
    }
    private static byte token(char c)throws IOException {
        return switch(c){case 'A','a'->0;case 'C','c'->1;case 'G','g'->2;case 'T','t'->3;case 'N','n'->4;default->throw new IOException("Unsupported original FASTA character: "+c+"; no replacement");};
    }
    private static final class LimitedInput extends FilterInputStream {
        private final long maximum;private long count;
        LimitedInput(InputStream input,long maximum){super(input);this.maximum=maximum;}
        private void consumed(int n)throws IOException {if(n>0){count=Math.addExact(count,n);if(count>maximum)throw new IOException("Complete original FASTA byte capacity exceeded");}}
        @Override public int read()throws IOException{int result=in.read();if(result!=-1)consumed(1);return result;}
        @Override public int read(byte[] b,int off,int len)throws IOException{int result=in.read(b,off,len);consumed(result);return result;}
    }

    /** Exactly the repeated-single-call pattern in the linked genomic author workflow.
     * This intentionally differs from deeplift's vectorized num_shufs call.
     */
    public static byte[][] shuffle(byte[] sequence,int count,long seed,long maximumCells)throws IOException {
        if(sequence==null||sequence.length<1||count<1||seed<0||seed>0xffff_ffffL)throw new IOException("Nonempty tokens, positive count and explicit uint32 NumPy seed required");
        capacity(Math.multiplyExact((long)sequence.length,count),maximumCells,"complete dinucleotide reference population");
        int[] sizes=new int[5];boolean[] present=new boolean[5];
        for(int i=0;i<sequence.length;i++){int token=sequence[i];if(token<0||token>4)throw new IOException("Only A,C,G,T and all-zero N tokens are supported");present[token]=true;if(i+1<sequence.length)sizes[token]++;}
        int[][] original=new int[5][];for(int t=0;t<5;t++)original[t]=new int[sizes[t]];
        int[] at=new int[5];for(int i=0;i+1<sequence.length;i++)original[sequence[i]][at[sequence[i]]++]=i+1;
        byte[][] result=new byte[count][];var random=new Mt(seed);
        for(int draw=0;draw<count;draw++) {
            interrupted();int[][] next=new int[5][];
            for(int t=0;t<5;t++) {
                next[t]=original[t].clone();if(!present[t])continue;
                int[] order=permutation(Math.max(0,next[t].length-1),random);
                for(int j=0;j<order.length;j++)next[t][j]=original[t][order[j]];
            }
            int[] used=new int[5];byte[] row=new byte[sequence.length];int index=0;row[0]=sequence[0];
            for(int j=1;j<row.length;j++){int t=sequence[index];if(used[t]>=next[t].length)throw new IOException("Original dinucleotide walk exhausted its complete outgoing population");index=next[t][used[t]++];row[j]=sequence[index];}
            result[draw]=row;
        }
        return result;
    }
    private static int[] permutation(int size,Mt random)throws IOException {
        int[] result=new int[size];for(int i=0;i<size;i++)result[i]=i;
        for(int i=size-1;i>0;i--){interrupted();int mask=i;mask|=mask>>>1;mask|=mask>>>2;mask|=mask>>>4;mask|=mask>>>8;mask|=mask>>>16;int j;do{j=random.next()&mask;}while(j>i);int old=result[i];result[i]=result[j];result[j]=old;}return result;
    }
    /** Legacy scalar-seeded NumPy RandomState MT19937; no global/shared state. */
    private static final class Mt {
        private final int[] state=new int[624];private int at=624;
        Mt(long seed){state[0]=(int)seed;for(int i=1;i<624;i++)state[i]=1812433253*(state[i-1]^(state[i-1]>>>30))+i;}
        int next(){
            if(at==624){int k=0,y;for(;k<227;k++){y=(state[k]&0x80000000)|(state[k+1]&0x7fffffff);state[k]=state[k+397]^(y>>>1)^((y&1)==0?0:0x9908b0df);}for(;k<623;k++){y=(state[k]&0x80000000)|(state[k+1]&0x7fffffff);state[k]=state[k-227]^(y>>>1)^((y&1)==0?0:0x9908b0df);}y=(state[623]&0x80000000)|(state[0]&0x7fffffff);state[623]=state[396]^(y>>>1)^((y&1)==0?0:0x9908b0df);at=0;}
            int y=state[at++];y^=y>>>11;y^=(y<<7)&0x9d2c5680;y^=(y<<15)&0xefc60000;y^=y>>>18;return y;
        }
    }

    /** Complete-reference hypothetical scores from original neural multipliers [reference][position][ACGT]. */
    public static double[][] hypothetical(double[][][] multipliers,byte[][] references,long maximumCells)throws IOException {
        if(multipliers==null||references==null||references.length==0||multipliers.length!=references.length||references[0].length==0)throw new IOException("Complete nonempty multiplier/reference population required");
        int length=references[0].length;capacity(Math.multiplyExact(Math.multiplyExact((long)references.length,length),4),maximumCells,"complete hypothetical calculation");
        double[][] result=new double[length][4];
        for(int r=0;r<references.length;r++) {
            interrupted();if(references[r].length!=length||multipliers[r].length!=length)throw new IOException("Incomplete multiplier/reference sequence");
            for(int i=0;i<length;i++) {
                int token=references[r][i];if(token<0||token>4||multipliers[r][i].length!=4)throw new IOException("Complete ACGT multiplier/reference axes required");
                for(double value:multipliers[r][i])finite(value);
                for(int hypothetical=0;hypothetical<4;hypothetical++){double sum=0;for(int base=0;base<4;base++)sum+=((base==hypothetical?1.0:0.0)-(base==token?1.0:0.0))*multipliers[r][i][base];result[i][hypothetical]+=sum;}
            }
        }
        for(double[] position:result)for(int base=0;base<4;base++){position[base]/=references.length;finite(position[base]);}return result;
    }
    /** Literal element-wise hypothetical * onehot, including signed zero at absent bases. */
    public static double[][] project(double[][] hypothetical,byte[] sequence)throws IOException {
        if(hypothetical==null||sequence==null||sequence.length==0||hypothetical.length!=sequence.length)throw new IOException("Complete hypothetical/sequence axes required");
        double[][] result=new double[sequence.length][4];
        for(int i=0;i<sequence.length;i++){interrupted();int token=sequence[i];if(token<0||token>4||hypothetical[i].length!=4)throw new IOException("Complete ACGT axes required");for(int base=0;base<4;base++){finite(hypothetical[i][base]);result[i][base]=hypothetical[i][base]*(base==token?1.0:0.0);}}return result;
    }
    /** Equal weight for every declared fold/replicate, with no model or position omitted. */
    public static double[][] mean(List<double[][]> models,long maximumCells)throws IOException {
        if(models==null||models.isEmpty()||models.get(0).length==0)throw new IOException("Complete nonempty model population required");
        int length=models.get(0).length;capacity(Math.multiplyExact(Math.multiplyExact((long)models.size(),length),4),maximumCells,"complete fold/replicate mean");
        double[][] result=new double[length][4];
        for(double[][] model:models){interrupted();if(model.length!=length)throw new IOException("Model position axes differ");for(int i=0;i<length;i++){if(model[i].length!=4)throw new IOException("Complete model ACGT axes required");for(int base=0;base<4;base++){finite(model[i][base]);result[i][base]+=model[i][base];}}}
        for(double[] position:result)for(int base=0;base<4;base++){position[base]/=models.size();finite(position[base]);}return result;
    }
    private static void capacity(long needed,long maximum,String what)throws IOException {if(maximum<1||needed>maximum)throw new IOException("Capacity exceeded for "+what+"; no subset admitted");}
    private static void finite(double value)throws IOException {if(!Double.isFinite(value))throw new IOException("Original genomic score is nonfinite; no repair or completed result");}
    private static void interrupted()throws InterruptedIOException {if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("Native genomic Deep SHAP interrupted; no completed result");}
}
