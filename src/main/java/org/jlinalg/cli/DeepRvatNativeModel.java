/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

import org.jlinalg.omics.CellexStatistics;

/** Inference using the thirty original archived DeepRVAT gene-impairment models. */
final class DeepRvatNativeModel {
    static final String ARCHIVE_SHA256 = "ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7";
    static final String WEIGHTS_SHA256 = "991797fcafdde27064bb89386352d33b685bf9dc6d872ec2bbe4b3439f13c387";
    static final List<String> ANNOTATIONS = List.of(
            "MAF_MB","CADD_raw","sift_score","polyphen_score","Consequence_splice_acceptor_variant","Consequence_splice_donor_variant",
            "Consequence_stop_gained","Consequence_frameshift_variant","Consequence_stop_lost","Consequence_start_lost",
            "Consequence_inframe_insertion","Consequence_inframe_deletion","Consequence_missense_variant",
            "Consequence_protein_altering_variant","Consequence_splice_region_variant","condel_score",
            "DeepSEA_PC_1","DeepSEA_PC_2","DeepSEA_PC_3","DeepSEA_PC_4","DeepSEA_PC_5","DeepSEA_PC_6","PrimateAI_score","AbSplice_DNA",
            "DeepRipe_plus_QKI_lip_hg2","DeepRipe_plus_QKI_clip_k5","DeepRipe_plus_KHDRBS1_clip_k5","DeepRipe_plus_ELAVL1_parclip",
            "DeepRipe_plus_TARDBP_parclip","DeepRipe_plus_HNRNPD_parclip","DeepRipe_plus_MBNL1_parclip","DeepRipe_plus_QKI_parclip",
            "SpliceAI_delta_score","alphamissense");
    static final int REPEATS = 30;
    private static final int[] DIMS = {34,20,20,10,10,1};
    private final Layer[] layers;
    private final boolean reverse;
    private final float[] zeroEmbedding;
    private final float emptyScore;

    record Layer(int inputs, int outputs, float[] weights, float[] bias) {
        void apply(float[] input, float[] output, boolean activate) {
            for (int i=0; i<outputs; i++) {
                float sum=0;
                int offset=i*inputs;
                for (int j=0; j<inputs; j++) sum=Math.fma(weights[offset+j],input[j],sum);
                float z=sum+bias[i];
                output[i] = activate && z<0 ? 0.01f*z : z;
            }
        }
    }

    /** Reused work arrays for scoring an arbitrary number of variants and sample/gene pairs. */
    static final class Workspace {
        final float[] variant = new float[34];
        final float[] phi1 = new float[20], phi2 = new float[20], pool = new float[20];
        final float[] rho1 = new float[10], rho2 = new float[10], output = new float[1];
    }

    DeepRvatNativeModel(Layer[] layers, boolean reverse) {
        this.layers=layers;
        this.reverse=reverse;
        var work=new Workspace();
        layers[0].apply(work.variant,work.phi1,true);
        layers[1].apply(work.phi1,work.phi2,true);
        zeroEmbedding=work.phi2.clone();
        emptyScore=readout(zeroEmbedding,work);
    }

    float score(float[] tensor, int slots, int[] activeSlots, int activeCount, Workspace work) {
        if (activeCount==0) return emptyScore;
        if (activeCount<slots) System.arraycopy(zeroEmbedding,0,work.pool,0,work.pool.length);
        else Arrays.fill(work.pool,Float.NEGATIVE_INFINITY);
        for (int n=0; n<activeCount; n++) {
            int slot=activeSlots[n];
            for (int f=0; f<34; f++) work.variant[f]=tensor[f*slots+slot];
            layers[0].apply(work.variant,work.phi1,true);
            layers[1].apply(work.phi1,work.phi2,true);
            for (int i=0; i<work.pool.length; i++) work.pool[i]=Math.max(work.pool[i],work.phi2[i]);
        }
        return readout(work.pool,work);
    }

    static int activeSlots(float[] tensor, int slots, int[] positions) {
        int n=0;
        for (int slot=0; slot<slots; slot++) {
            for (int f=0; f<34; f++) {
                if (tensor[f*slots+slot] != 0f) {
                    positions[n++]=slot;
                    break;
                }
            }
        }
        return n;
    }

    private float readout(float[] pool, Workspace work) {
        layers[2].apply(pool,work.rho1,true);
        layers[3].apply(work.rho1,work.rho2,true);
        layers[4].apply(work.rho2,work.output,false);
        float logit=reverse ? -work.output[0] : work.output[0];
        return 1f/(1f+(float)Math.exp(-logit));
    }

    static float mean(double[] scores) {
        return (float)CellexStatistics.numpySum(scores,true)/scores.length;
    }

    static void originalRepeats(double[] scores) {
        if (scores.length!=REPEATS) throw new IllegalArgumentException("The publication-release model archive contains 30 checkpoints.");
        // The v1.0.0 loader matches a repeat name anywhere in each path. Snakemake supplies all paths in numeric order.
        for (int repeat=1; repeat<=2; repeat++) {
            float sum=(float)scores[repeat];
            for (int index=10*repeat; index<10*repeat+10; index++) sum+=(float)scores[index];
            scores[repeat]=sum/11f;
        }
    }

    static DeepRvatNativeModel[] load(Path archive) throws IOException {
        if (!FollowupSupport.hash(archive).equals(ARCHIVE_SHA256)) throw new IOException(
                "Model ZIP SHA-256 mismatch. Restore the unchanged authors' pretrained_models.zip from Zenodo record 12772611.");
        MessageDigest hash;
        try { hash=MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException e) { throw new IllegalStateException(e); }
        var models=new DeepRvatNativeModel[REPEATS];
        try (var zip=new ZipFile(archive.toFile())) {
            for (int r=0; r<REPEATS; r++) {
                String name="repeat_"+r+"/best/bag_0.ckpt";
                ZipEntry checkpoint=zip.getEntry(name);
                if (checkpoint==null) throw new IOException("Missing published checkpoint "+name);
                try (var stream=zip.getInputStream(checkpoint)) {
                    models[r]=readCheckpoint(stream.readAllBytes(),zip.getEntry(name+".reverse")!=null,hash);
                }
            }
        }
        if (!HexFormat.of().formatHex(hash.digest()).equals(WEIGHTS_SHA256)) throw new IOException("Unexpected model tensor values. Restore the original complete model ZIP.");
        return models;
    }

    static DeepRvatNativeModel readCheckpoint(byte[] checkpoint, boolean reverse, MessageDigest hash) throws IOException {
        // PyTorch emits STORED members with trailing data descriptors. The central directory contains their actual sizes.
        // The checksum-pinned state dictionary identifies the ten contiguous CPU float32 storages; no pickle is executed.
        try (var inner=org.apache.commons.compress.archivers.zip.ZipFile.builder().setByteArray(checkpoint).get()) {
            var layers=new Layer[DIMS.length-1];
            for (int i=0; i<layers.length; i++) {
                float[] weights=storage(inner,2*i,DIMS[i]*DIMS[i+1],hash);
                float[] bias=storage(inner,2*i+1,DIMS[i+1],hash);
                layers[i]=new Layer(DIMS[i],DIMS[i+1],weights,bias);
            }
            return new DeepRvatNativeModel(layers,reverse);
        }
    }

    private static float[] storage(org.apache.commons.compress.archivers.zip.ZipFile inner,int index,int size,MessageDigest digest) throws IOException {
        var entry=inner.getEntry("archive/data/"+index);
        if (entry==null || entry.getSize()!=size*Float.BYTES) throw new IOException("Published tensor storage missing or wrong size: "+index);
        byte[] data;
        try (var source=inner.getInputStream(entry)) {
            data=source.readNBytes(size*Float.BYTES+1);
        }
        if (data.length!=size*Float.BYTES) throw new IOException("Incomplete tensor storage: "+index);
        digest.update(data);
        float[] values=new float[data.length/4];
        ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN).asFloatBuffer().get(values);
        return values;
    }
}
