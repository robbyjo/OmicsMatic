/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.jocl.*;
import static org.jocl.CL.*;

/** Exact tiled search on OpenCL GPUs. No full pairwise matrix or CPU fallback. */
final class AtlasGpu implements AutoCloseable {
    private static final int LANES=128;
    private static final String PROGRAM="""
        #pragma OPENCL EXTENSION cl_khr_fp64 : enable
        #pragma OPENCL FP_CONTRACT OFF
        inline int earlier(double a, int ai, double b, int bi) {
            return a < b || (a == b && ai < bi);
        }
        // One workgroup owns a query. Carry 128 sorted candidates between blocks.
        __kernel void search(__global const double *ref, __global const double *q,
          int n, int width, int start, int stop, int cosine, int self_offset,
          __global double *best, __global int *ids) {
            const int lane=get_local_id(0);
            const int row=get_group_id(0), pos=row*128+lane;
            __local double d[256];
            __local int id[256];
            __local int improve;
            d[lane]=start==0 ? INFINITY : best[pos];
            id[lane]=start==0 ? 2147483647 : ids[pos];
            for (int first=start;first<stop;first+=128) {
                int j=first+lane, a=lane+128;
                double v=0;
                if (j<stop) {
                    for (int k=0;k<width;k++) {
                        double x=ref[k*n+j], y=q[row*width+k];
                        v+=cosine ? x*y : (x-y)*(x-y);
                    }
                    if (cosine) v=clamp(1.0-v,0.0,2.0);
                    if (self_offset>=0 && j==self_offset+row) v=-1.0;
                }
                d[a]=j<stop ? v : INFINITY;
                id[a]=j<stop ? j : 2147483647;
                if (!lane) improve=0;
                barrier(CLK_LOCAL_MEM_FENCE);
                if (earlier(d[a],id[a],d[127],id[127])) atomic_or(&improve,1);
                barrier(CLK_LOCAL_MEM_FENCE);
                int merge=improve;
                barrier(CLK_LOCAL_MEM_FENCE);
                if (!merge) continue;
                // Sort second half descending and bitonically merge with the first.
                for (int size=2;size<=256;size*=2) {
                    for (int hop=size/2;hop;hop/=2) {
                        if (size==256 || lane<64) {
                            int lo=2*lane-(lane&(hop-1))+(size==256?0:128);
                            int hi=lo+hop;
                            int asc=size==256 || (lo & size)==0;
                            if (asc ? earlier(d[hi],id[hi],d[lo],id[lo])
                                    : earlier(d[lo],id[lo],d[hi],id[hi])) {
                                double t=d[lo]; d[lo]=d[hi]; d[hi]=t;
                                int x=id[lo]; id[lo]=id[hi]; id[hi]=x;
                            }
                        }
                        barrier(CLK_LOCAL_MEM_FENCE);
                    }
                }
            }
            best[pos]=d[lane];
            ids[pos]=id[lane];
        }
        """;
    private cl_context context;
    private cl_command_queue queue;
    private cl_program program;
    private cl_kernel kernel;
    private cl_mem reference;
    private int n, width;
    private final List<cl_mem> buffers=new ArrayList<>();
    private final int[] error=new int[1];

    private static void check(int code) throws IOException {
        if (code!=CL_SUCCESS)
            throw new IOException("OpenCL error "+code+". Check memory, the GPU driver and FP64 support");
    }
    private static String name(cl_device_id device,int key) throws IOException {
        byte[] b=new byte[4096];
        check(clGetDeviceInfo(device,key,b.length,Pointer.to(b),null));
        return new String(b,StandardCharsets.UTF_8).trim();
    }
    private static VariantScoreAnalysis.Unavailable missing(String what) {
        return new VariantScoreAnalysis.Unavailable(what+". Install an OpenCL driver for a GPU supporting double precision or skip gpu-atlas");
    }
    static AtlasGpu create(int index,Map<String,Object> manifest) throws IOException {
        AtlasGpu gpu=new AtlasGpu();
        boolean ready=false;
        try {
            gpu.open(index,manifest);
            ready=true;
            return gpu;
        } catch (LinkageError e) {
            throw missing("Java OpenCL binding or driver unavailable");
        } catch (CLException e) {
            if (e.getStatus()==-1001 || e.getStatus()==CL_DEVICE_NOT_FOUND) throw missing("No matching OpenCL GPU");
            throw new IOException("OpenCL initialization failed. "+e.getMessage(),e);
        } finally {
            if (!ready) gpu.close();
        }
    }
    @SuppressWarnings("deprecation") private void open(int index,Map<String,Object> manifest) throws IOException {
        int[] count={0};
        int result=clGetPlatformIDs(0,null,count);
        if (result==-1001 || (result==0 && count[0]==0)) throw missing("OpenCL platform unavailable");
        check(result);
        var platforms=new cl_platform_id[count[0]];
        check(clGetPlatformIDs(count[0],platforms,null));
        var devices=new ArrayList<cl_device_id>();
        for (var p:platforms) {
            try {
                int status=clGetDeviceIDs(p,CL_DEVICE_TYPE_GPU,0,null,count);
                if (status==CL_DEVICE_NOT_FOUND) continue;
                check(status);
            } catch (CLException e) {
                if (e.getStatus()==CL_DEVICE_NOT_FOUND) continue;
                throw e;
            }
            var ds=new cl_device_id[count[0]];
            check(clGetDeviceIDs(p,CL_DEVICE_TYPE_GPU,count[0],ds,null));
            Collections.addAll(devices,ds);
        }
        if (index>=devices.size()) throw missing("No OpenCL GPU "+index+" among "+devices.size()+" GPU devices");
        var device=devices.get(index);
        manifest.put("gpu",name(device,CL_DEVICE_NAME));
        manifest.put("opencl",name(device,CL_DEVICE_VERSION));
        manifest.put("driver",name(device,CL_DRIVER_VERSION));
        long[] fp=new long[1];
        check(clGetDeviceInfo(device,CL_DEVICE_DOUBLE_FP_CONFIG,8,Pointer.to(fp),null));
        if (fp[0]==0) throw missing("Device lacks FP64 support");
        context=clCreateContext(null,1,new cl_device_id[]{device},null,null,error);
        check(error[0]);
        queue=clCreateCommandQueue(context,device,0,error); // Required for OpenCL 1.2 device support.
        check(error[0]);
        program=clCreateProgramWithSource(context,1,new String[]{PROGRAM},null,error);
        check(error[0]);
        check(clBuildProgram(program,0,null,"-cl-std=CL1.2",null,null));
        kernel=clCreateKernel(program,"search",error);
        check(error[0]);
    }
    private cl_mem buffer(long bytes,double[] initial) throws IOException {
        long flags=initial==null ? CL_MEM_READ_WRITE : CL_MEM_COPY_HOST_PTR|CL_MEM_READ_ONLY;
        var mem=clCreateBuffer(context,flags,bytes,initial==null ? null : Pointer.to(initial),error);
        check(error[0]);
        buffers.add(mem);
        return mem;
    }
    private void arg(int index,int value) throws IOException {
        check(clSetKernelArg(kernel,index,4,Pointer.to(new int[]{value})));
    }
    private void arg(int index,cl_mem value) throws IOException {
        check(clSetKernelArg(kernel,index,Sizeof.cl_mem,Pointer.to(value)));
    }
    void fit(double[][] values) throws IOException {
        n=values.length;
        width=values[0].length;
        double[] t=new double[Math.multiplyExact(n,width)];
        for (int i=0;i<n;i++)
            for (int j=0;j<width;j++) t[j*n+i]=values[i][j];
        reference=buffer(8L*t.length,t);
        arg(0,reference);
        arg(2,n);
        arg(3,width);
    }
    interface Sink { void row(int index,int[] ids,double[] distances) throws IOException; }

    int find(double[][] values,boolean self,boolean cosine,int k,Sink out) throws IOException {
        if (k<1 || k>=LANES || k>n || values[0].length!=width) throw new IOException("Invalid search dimensions");
        int batch=Math.min(2048,values.length);
        double[] block=new double[batch*width],dist=new double[batch*LANES];
        int[] ids=new int[batch*LANES];
        int ties=0;
        var query=buffer(8L*block.length,null);
        var best=buffer(8L*dist.length,null);
        var index=buffer(4L*ids.length,null);
        arg(1,query);arg(6,cosine ? 1 : 0);arg(8,best);arg(9,index);
        for (int begin=0;begin<values.length;begin+=batch) {
            int m=Math.min(batch,values.length-begin);
            for (int i=0;i<m;i++) System.arraycopy(values[begin+i],0,block,i*width,width);
            check(clEnqueueWriteBuffer(queue,query,true,0,8L*m*width,Pointer.to(block),0,null,null));
            arg(7,self ? begin : -1);
            // Bound each kernel launch, including on GPUs driving a display.
            for (int start=0;start<n;start+=8192) {
                arg(4,start);arg(5,Math.min(n,start+8192));
                check(clEnqueueNDRangeKernel(queue,kernel,1,null,new long[]{(long)m*LANES},
                        new long[]{LANES},0,null,null));
                check(clFinish(queue));
            }
            check(clEnqueueReadBuffer(queue,index,true,0,4L*m*LANES,Pointer.to(ids),0,null,null));
            check(clEnqueueReadBuffer(queue,best,true,0,8L*m*LANES,Pointer.to(dist),0,null,null));
            for (int i=0;i<m;i++) {
                int b=i*LANES;
                if (self && ids[b]!=begin+i) throw new IOException("Invalid self neighbor");
                if (k<n && dist[b+k-1]==dist[b+k]) ties++;
                int[] row=Arrays.copyOfRange(ids,b,b+k);
                double[] d=new double[k];
                for (int j=0;j<k;j++) {
                    double x=dist[b+j];
                    if (row[j]<0 || row[j]>=n || !Double.isFinite(x) || (j>0 && x<dist[b+j-1]))
                        throw new IOException("Invalid GPU search result at row "+(begin+i+1));
                    d[j]=self && j==0 ? 0 : cosine ? x : Math.sqrt(x);
                }
                out.row(begin+i,row,d);
            }
        }
        return ties;
    }
    @Override public void close() {
        for (var b:buffers) clReleaseMemObject(b);
        if (kernel!=null) clReleaseKernel(kernel);
        if (program!=null) clReleaseProgram(program);
        if (queue!=null) clReleaseCommandQueue(queue);
        if (context!=null) clReleaseContext(context);
    }
}
