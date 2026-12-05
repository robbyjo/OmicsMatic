/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.BufferedWriter;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.StringWriter;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DeepRvatNativeTest {
    @TempDir Path temp;

    private static DeepRvatNativeModel basic(boolean reverse,float amplitude) {
        int[] dims={34,20,20,10,10,1};
        var layers=new DeepRvatNativeModel.Layer[5];
        for (int i=0;i<layers.length;i++) {
            float[] weights=new float[dims[i]*dims[i+1]];
            weights[0]=i==4?amplitude:1;
            layers[i]=new DeepRvatNativeModel.Layer(dims[i],dims[i+1],weights,new float[dims[i+1]]);
        }
        return new DeepRvatNativeModel(layers,reverse);
    }

    @Test void sparsePaddingRemainsARealPhiInputAndReversePrecedesSigmoid() {
        var model=basic(false,1_000_000f);
        var work=new DeepRvatNativeModel.Workspace();
        float[] tensor=new float[34];
        tensor[0]=-10;
        int[] positions=new int[2];
        int n=DeepRvatNativeModel.activeSlots(tensor,1,positions);
        assertEquals(1,n);
        assertEquals(1/(1+Math.exp(.1)),model.score(tensor,1,positions,n,work),2e-7);
        assertEquals(1/(1+Math.exp(-.1)),basic(true,1_000_000f).score(tensor,1,positions,n,work),2e-7);
        float[] padded=new float[68];
        padded[0]=-10;
        n=DeepRvatNativeModel.activeSlots(padded,2,positions);
        assertEquals(1,n);
        assertEquals(.5f,model.score(padded,2,positions,n,work));
        assertEquals(.5f,model.score(new float[68],2,positions,0,work));
    }

    @Test void poolingIncludesAllNonzeroSlotsAndPropagatesNan() {
        var model=basic(false,1);
        float[] data=new float[102];
        data[0]=1; data[1]=3; data[2]=2;
        int[] positions=new int[3];
        int n=DeepRvatNativeModel.activeSlots(data,3,positions);
        assertEquals(3,n);
        var w=new DeepRvatNativeModel.Workspace();
        assertEquals(1/(1+Math.exp(-3)),model.score(data,3,positions,n,w),1e-7);
        data[0]=3;data[1]=1;
        assertEquals(1/(1+Math.exp(-3)),model.score(data,3,positions,n,w),1e-7);
        data[0]=Float.NaN;
        assertTrue(Float.isNaN(model.score(data,3,positions,n,w)));
        double[] values=new double[30]; Arrays.fill(values,0.25);
        assertEquals(0.25f,DeepRvatNativeModel.mean(values));
        values[29]=Double.NaN;assertTrue(Float.isNaN(DeepRvatNativeModel.mean(values)));
    }

    private Path tensor(String name, String dtype, boolean fortran) throws IOException {
        String fields="{'descr': '"+dtype+"', 'fortran_order': "+(fortran?"True":"False")+", 'shape': (1, 2, 34, 2), }";
        int padding=Math.floorMod(-11-fields.length(),64);
        byte[] header=(fields+" ".repeat(padding)+"\n").getBytes(StandardCharsets.US_ASCII);
        ByteBuffer b=ByteBuffer.allocate(10+header.length+2*34*2*4).order(ByteOrder.LITTLE_ENDIAN);
        b.put((byte)0x93).put("NUMPY".getBytes(StandardCharsets.US_ASCII)).put((byte)1).put((byte)0).putShort((short)header.length).put(header);
        b.putFloat(2);b.putFloat(1);
        return Files.write(temp.resolve(name),b.array());
    }

    @Test void originalNpyRankLimitIsPreservedAndNewCellsKeepOrderedSourceAxes() throws Exception {
        Path input=tensor("data.npy","<f4",false);
        assertThrows(IOException.class,()->PopsWorkflowNpy.inspect(input,65536,Long.MAX_VALUE));
        var npy=PopsWorkflowNpy.inspect(input,65536,Long.MAX_VALUE,4);
        assertTrue(npy.isLittleEndianContiguousFloat32());
        StringWriter table=new StringWriter();
        try (var out=new BufferedWriter(table)) {
            assertEquals(0,DeepRvatNativeCli.evaluate(npy,new DeepRvatNativeModel[]{basic(false,1),basic(true,1)},
                    List.of("sample"),List.of("Y","X"),false,out));
        }
        String[] rows=table.toString().lines().toArray(String[]::new);
        String[] first=rows[0].split("\t"),second=rows[1].split("\t");
        assertEquals("Y",first[1]);assertEquals("X",second[1]);
        assertEquals(1/(1+Math.exp(-2)),Double.parseDouble(first[2]),1e-7);
        assertEquals(1/(1+Math.exp(2)),Double.parseDouble(first[3]),1e-7);
        assertEquals(.5,Double.parseDouble(first[4]),1e-7);
        assertEquals(.5,Double.parseDouble(second[2]),1e-7);
        var wrongType=PopsWorkflowNpy.inspect(tensor("i4.npy","<i4",false),65536,Long.MAX_VALUE,4);
        assertThrows(IOException.class,wrongType::openContiguousFloat32Payload);
        var wrongOrder=PopsWorkflowNpy.inspect(tensor("f.npy","<f4",true),65536,Long.MAX_VALUE,4);
        assertThrows(IOException.class,wrongOrder::openContiguousFloat32Payload);
    }

    @Test void sourceGroupingMatchesSubstringSelectionOnJointCheckpointList() {
        double[] values=new double[30];
        for (int i=0;i<values.length;i++) values[i]=i;
        DeepRvatNativeModel.originalRepeats(values);
        assertEquals((1+145)/11f,values[1]);
        assertEquals((2+245)/11f,values[2]);
        for (int i=3;i<30;i++) assertEquals(i,values[i]);
        assertNotEquals(14.5f,DeepRvatNativeModel.mean(values));
    }

    @Test void loadsStoredTensorMembersWithTrailingDataDescriptors() throws Exception {
        // Ten zero-filled shapes written with Python zipfile.ZIP_STORED to a non-seekable stream.
        byte[] zip;
        try (var in=getClass().getResourceAsStream("/deeprvat/stored-descriptor-checkpoint.zip")) {
            assertNotNull(in);
            zip=in.readAllBytes();
        }
        assertEquals(8,zip[6]&8);
        assertEquals(0,zip[8]);
        var model=DeepRvatNativeModel.readCheckpoint(zip,false,MessageDigest.getInstance("SHA-256"));
        assertEquals(.5f,model.score(new float[34],1,new int[1],0,new DeepRvatNativeModel.Workspace()));
    }

    @Test void requiresCompleteOriginalAnnotationOrder() throws Exception {
        Path manifest=temp.resolve("manifest.json");
        String names=String.join("\",\"",DeepRvatNativeModel.ANNOTATIONS);
        String data="{\"schema_version\":1,\"annotation_names\":[\""+names+"\"]}";
        Files.writeString(manifest,data);
        assertEquals(1,DeepRvatNativeCli.readManifest(manifest).get("schema_version"));
        Files.writeString(manifest,data.replace("MAF_MB","MAF"));
        assertThrows(IOException.class,()->DeepRvatNativeCli.readManifest(manifest));
    }

    @Test void unavailableInputsAndWrongModelDigestHaveSeparateActionableExits() throws Exception {
        Path input=Files.createDirectory(temp.resolve("native-inputs"));
        Path model=temp.resolve("models.zip");
        Path first=temp.resolve("missing");
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,DeepRvatNativeCli.run(new String[]{"--inputs",input.toString(),"--models",model.toString(),"--out",first.toString()},log,log));
            assertTrue(Files.readString(first.resolve("WARNINGS.md")).contains("SKIP3"));
            assertFalse(Files.exists(first.resolve("results")));
            Files.writeString(input.resolve("manifest.json"),"{}");
            Files.writeString(model,"wrong release");
            Path failed=temp.resolve("wrong");
            assertEquals(2,DeepRvatNativeCli.run(new String[]{"--inputs",input.toString(),"--models",model.toString(),"--out",failed.toString()},log,log));
            assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("SHA-256 mismatch"));
            assertFalse(Files.exists(failed.resolve("results")));
            assertFalse(Files.exists(failed.resolve("scores.partial")));
        }
    }
}
