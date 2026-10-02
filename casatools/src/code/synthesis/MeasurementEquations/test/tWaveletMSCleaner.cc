// Numerical regression tests for wavelet kernels, masks, and CLEAN responses.
#include <synthesis/MeasurementEquations/WaveletMSCleaner.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace casacore;
class Probe : public casa::WaveletMSCleaner {
public:
  using WaveletMSCleaner::makeScaleDiff;
  using WaveletMSCleaner::makeWavelet;
  using WaveletMSCleaner::selectionScore;
  const Matrix<Float>& mask(Int s) const { return itsScaleMasks[s]; }
  const Matrix<Float>& filtered(Int s) const { return itsDirtyConvScales[s]; }
  const Matrix<Float>& response(Int s) const { return itsPsfConvScales[s]; }
};
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
void near(double value, double target, double tolerance, const char* message) {
  if (!std::isfinite(value) || std::abs(value-target)>tolerance) {
    std::cerr << message << ": got " << value << ", expected " << target << '\n';
    throw std::runtime_error(message);
  }
}
void kernels(Int n) {
  Probe p;
  Matrix<Float> g(n,n), broad(n,n), dog(n,n), point(n,n);
  p.makeScaleDiff(g,3,3); p.makeScaleDiff(broad,8,8);
  p.makeScaleDiff(dog,3,8); p.makeScaleDiff(point,0,3);
  const Int c=n/2;
  near(sum(g),1,2e-6,"Gaussian has unit sum");
  near(sum(broad),1,3e-6,"broad Gaussian has unit sum");
  near(sum(dog),0,3e-6,"DoG has zero mean");
  near(g(c,c),1/(2*std::acos(-1.)*9),1e-6,"center follows Gaussian formula");
  near(g(c+3,c)/g(c,c),std::exp(-0.5),1e-6,"Gaussian width is sigma");
  require(broad(c+8,c)>0,"support must extend beyond five pixels");
  require(g(c+16,c)==0,"Gaussian support ends at five sigma");
  require(dog(c,c)<0 && max(dog)>0,"DoG contains both signs");
  near(max(abs(dog-(broad-g))),0,3e-6,"DoG is broad minus narrow");
  near(sum(point),0,3e-6,"zero-width pair is a zero-mean band");
  Matrix<Float> delta(n,n);delta=0;delta(c,c)=1;
  near(max(abs(point-(g-delta))),0,3e-6,"first DoG is Gaussian minus delta");
  near(max(abs(broad-dog-point-delta)),0,4e-6,"DoG bands including zero telescope to identity");
  for (Int d=1;d<16;++d) near(dog(c-d,c),dog(c+d,c),1e-7,"kernel symmetry");
}
void masks() {
  Probe p;
  const Int n=128,c=n/2;
  Vector<Float> scales(3);scales[0]=0;scales[1]=3;scales[2]=8;
  Matrix<Float> psf(n,n);psf=0;psf(c,c)=1;
  p.defineScales(scales);p.setPsf(psf);p.makePsfScales();
  Matrix<Float> mask(n,n);mask=1;
  p.setMask(mask);
  near(p.mask(1)(c,c),1,0,"all-ones mask accepts zero-mean DoG");
  near(p.mask(1)(20,c),0,0,"exclude support outside image");
  near(p.mask(0)(0,0),0,0,"finest DoG has Gaussian support, not point support");
  mask(c,c)=0;p.setMask(mask);
  near(p.mask(1)(c,c),0,0,"masked-out center stays excluded");
  mask=1;for(Int y=0;y<n;++y)for(Int x=0;x<c;++x)mask(x,y)=0;
  p.setMask(mask);
  near(p.mask(1)(c,c),0,0,"insufficient mask coverage is rejected");
  near(p.mask(1)(c+12,c),1,0,"wavelet fits within large mask region");
  mask=0.5;p.setMask(mask,-1);
  near(p.mask(1)(c,c),0.5,1e-5,"weighted masks use nonnegative coverage");
  mask=0;p.setMask(mask);
}
void cleanAtom(Int n) {
  Probe p,q;
  Vector<Float> scales(3);scales[0]=0;scales[1]=3;scales[2]=8;
  Matrix<Float> psf(n,n),truth(n,n),model(n,n),mask(n,n);
  psf=0;psf(n/2,n/2)=1;model=0;mask=1;
  p.makeScaleDiff(truth,3,8);
  p.defineScales(scales);p.setPsf(psf);p.makePsfScales();
  p.setcontrol(CleanEnums::MULTISCALE,1,0.2,Quantity(0,"Jy"));
  p.setSmallScaleBias(0);p.ignoreCenterBox(true);p.setMask(mask);
  p.setDirty(truth);p.makeDirtyScales();
  near(max(p.response(1)),sum(truth*truth),1e-6,"PSF self-response is kernel energy");
  p.clean(model);
  near(max(abs(model-0.2f*truth)),0,2e-6,"one CLEAN step recovers scaled wavelet atom");
  const Matrix<Float> residual=p.residual(model);
  near(max(abs(residual-0.8f*truth)),0,2e-6,"residual agrees with forward model");
  Matrix<Float> updated(p.filtered(1).copy());
  p.update(residual);
  near(max(abs(updated-p.filtered(1))),0,2e-6,"incremental filtered residual is consistent");
  q.setPsf(psf);q.setDirty(truth);
  q.setscales(scales);
  near(max(abs(p.response(1)-q.response(1))),0,1e-7,"setup routes have identical normalization");
  require(max(abs(q.filtered(1)))>0,"setscales initializes filtered residuals before setcontrol");
}
// Independent spatial convolution with a three-lobed dirty beam.
Matrix<Float> dirtyAtom(const Matrix<Float>& atom) {
  const Int n=atom.nrow(); Matrix<Float> result(n,n);
  for(Int y=0;y<n;++y) for(Int x=0;x<n;++x)
    result(x,y)=atom(x,y)+0.3f*atom((x+n-2)%n,y)+0.3f*atom((x+2)%n,y);
  return result;
}
void paperRule(Int n, Float sign=1) {
  Probe p;
  const Int c=n/2;
  Vector<Float> scales(3); scales[0]=0;scales[1]=3;scales[2]=8;
  Matrix<Float> psf(n,n), mask(n,n), model(n,n), residual(n,n);
  psf=0;psf(c,c)=1;psf(c-2,c)=psf(c+2,c)=0.3;
  mask=1;model=0;
  Matrix<Float> atoms[3], dirty[3];
  for(Int j=0;j<3;++j) {
    atoms[j].resize(n,n);p.makeScaleDiff(atoms[j],scales[j],scales[std::min(j+1,2)]);
    dirty[j]=dirtyAtom(atoms[j]);
  }
  residual=sign*(dirty[1]+0.4f*dirty[2]);
  p.defineScales(scales);p.setPsf(psf);p.makePsfScales();
  p.setDirty(residual);p.makeDirtyScales();p.setMask(mask);p.ignoreCenterBox(true);
  // A nonzero small-scale bias must not modify the analytic rule.
  p.setSmallScaleBias(0.9);
  p.setcontrol(CleanEnums::MULTISCALE,1,0.2,Quantity(0,"Jy"));
  Double best=-1, amplitude=0;Int winner=-1;
  for(Int j=0;j<3;++j) {
    Double energy=0, cleanEnergy=0, correlation=0;
    for(Int y=0;y<n;++y) for(Int x=0;x<n;++x) {
      energy+=Double(dirty[j](x,y))*dirty[j](x,y);
      cleanEnergy+=Double(atoms[j](x,y))*atoms[j](x,y);
      correlation+=Double(dirty[j](x,y))*residual(x,y);
    }
    const Double norm=std::sqrt(energy*cleanEnergy);
    near(p.selectionScore(j,-0.7,0,0,0.01),0.7/norm,2e-4/norm,
         "selection uses both L2 norms and absolute correlation");
    near(max(p.response(j)),energy,2e-6,"amplitude denominator is dirty-wavelet energy");
    const Double score=std::abs(correlation)/norm;
    if(score>best) {best=score;winner=j;amplitude=correlation/energy;}
  }
  p.clean(model);
  near(max(abs(model-Float(0.2*amplitude)*atoms[winner])),0,3e-6,
       "selected atom and amplitude agree with independent paper score");
  Matrix<Float> incremental[3];
  for(Int j=0;j<3;++j) incremental[j]=p.filtered(j).copy();
  p.update(p.residual(model));
  for(Int j=0;j<3;++j)
    near(max(abs(incremental[j]-p.filtered(j))),0,3e-6,
         "dirty-dictionary cross responses match recomputed residuals");
  Vector<Float> weights(3);weights=2;p.setScaleWeights(weights);
  near(p.selectionScore(1,0.7,0,0,0),
       2*0.7/std::sqrt(Double(sum(dirty[1]*dirty[1]))*sum(atoms[1]*atoms[1])),
       1e-3,"custom weights multiply the analytic score");
}
// Direct DFT of a centered real atom: independent of FFT layout/phase handling.
Double transfer(const Matrix<Float>& atom, Int kx, Int ky) {
  Double re=0,im=0; const Int nx=atom.nrow(),ny=atom.ncolumn();
  for(Int y=0;y<ny;++y) for(Int x=0;x<nx;++x) {
    Double phase=2*std::acos(-1.)*(Double(kx)*(x-nx/2)/nx+Double(ky)*(y-ny/2)/ny);
    re+=atom(x,y)*std::cos(phase);im-=atom(x,y)*std::sin(phase);
  }
  near(im,0,2e-6,"radial kernel is centered and real in Fourier space");
  return re;
}
Double meyerLow(Double f, Double s) {
  Double t=3*f*s-1;
  if(t<=0) return 1;
  if(t>=1) return 0;
  return std::cos(std::acos(-1.)/2*(35*std::pow(t,4)-84*std::pow(t,5)+70*std::pow(t,6)-20*std::pow(t,7)));
}
void familyKernels(const String& family, Int nx, Int ny) {
  Probe p;p.setWaveletType(family);
  Matrix<Float> a(nx,ny),b(nx,ny),low(nx,ny),point(nx,ny);
  p.makeWavelet(a,3,6);p.makeWavelet(b,6,12);p.makeWavelet(low,12,12);p.makeWavelet(point,0,3);
  near(sum(a),0,3e-6,"band has zero DC");near(sum(low),1,3e-6,"low-pass has unit DC");
  near(sum(point),0,3e-6,"zero-width pair has no DC");
  for(Int kx : {0,1,3,5,7,11,16,24}) for(Int ky : {0,2,-3}) {
    const Double f=std::hypot(Double(kx)/nx,Double(ky)/ny);
    const Double va=transfer(a,kx,ky),vb=transfer(b,kx,ky),vl=transfer(low,kx,ky);
    const Double finest=transfer(point,kx,ky);
    near(finest*finest+va*va+vb*vb+vl*vl,1,6e-6,"full squared partition includes finest complementary band");
    if(family=="dob") {
      near(va, (f<=1./6 ? 1:0)-(f<=1./3 ? 1:0),3e-6,"DoB is exactly a Fourier annulus");
      near(vl, f<=1./12 ? 1:0,3e-6,"Bessel low-pass is exactly a Fourier disk");
    } else {
      near(va,-std::sqrt(std::max(0.,std::pow(meyerLow(f,3),2)-std::pow(meyerLow(f,6),2))),3e-6,"Meyer sine/cosine transition");
      near(va*va+vb*vb+vl*vl,std::pow(meyerLow(f,3),2),5e-6,"Meyer squared partition across bands");
    }
  }
  if(family=="dob") {
    near(sum(a*b),0,1e-7,"adjacent DoB bands are orthogonal");
    near(sum(point*a),0,1e-7,"finest DoB band is orthogonal to the next band");
    near(sum(point*low),0,1e-7,"finest DoB does not overlap final low-pass");
  }
  bool rejected=false;
  try {p.makeWavelet(a,0.001,0.002);} catch(const AipsError&) {rejected=true;}
  require(rejected,"unresolved Fourier bands must be rejected");
}
void familyClean(const String& family, Int nx, Int ny, Int dx, Int dy, Bool beam=false) {
  Probe p;
  p.setWaveletType(family);
  Vector<Float> scales(3);scales[0]=3;scales[1]=6;scales[2]=12;
  Matrix<Float> atom(nx,ny),truth(nx,ny),psf(nx,ny),model(nx,ny),mask(nx,ny);
  p.makeWavelet(atom,6,12);
  for(Int y=0;y<ny;++y) for(Int x=0;x<nx;++x)
    truth(x,y)=-atom((x-dx+nx)%nx,(y-dy+ny)%ny);
  psf=0;psf(nx/2,ny/2)=1;model=0;mask=1;
  Matrix<Float> observed(truth.copy());
  if(beam) {
    psf(nx/2-2,ny/2)=psf(nx/2+2,ny/2)=0.3;
    for(Int y=0;y<ny;++y) for(Int x=0;x<nx;++x)
      observed(x,y)=truth(x,y)+0.3f*truth((x+nx-2)%nx,y)+0.3f*truth((x+2)%nx,y);
  }
  p.defineScales(scales);p.setPsf(psf);p.makePsfScales();p.setDirty(observed);p.makeDirtyScales();
  p.setMask(mask);p.ignoreCenterBox(true);
  near(p.mask(1)(0,0),1,0,"full mask accepts periodic long-tailed atoms at edges");
  Vector<Float> weights(3);weights=1e-6;weights[1]=1;p.setScaleWeights(weights);
  p.setcontrol(CleanEnums::MULTISCALE,2,0.2,Quantity(0,"Jy"));
  p.clean(model);
  near(max(abs(model-0.36f*truth)),0,3e-6,"periodic off-center atom is fitted for two iterations");
  Matrix<Float> incremental[3];for(Int j=0;j<3;++j) incremental[j]=p.filtered(j).copy();
  p.update(p.residual(model));
  for(Int j=0;j<3;++j) near(max(abs(incremental[j]-p.filtered(j))),0,3e-6,"periodic cross-response equals fresh residual filtering");
  mask(nx/2,ny/2)=0;p.setMask(mask);
  near(p.mask(1)(nx/2,ny/2),0,0,"periodic coverage still respects excluded centers");
}
int main() {
  try {
    for(Int n : {64,65,128}) kernels(n);
    masks();cleanAtom(128);cleanAtom(129);paperRule(128);paperRule(129);paperRule(128,-1);
    for(const String family : {String("dob"),String("meyer")}) {
      familyKernels(family,64,65);familyKernels(family,65,64);
      familyClean(family,64,64,0,0);familyClean(family,65,64,19,-23);
      familyClean(family,64,65,-25,24);familyClean(family,65,65,19,-23,true);
    }
    std::cout << "Wavelet kernel, mask, and CLEAN regression tests passed\n";
  } catch(const std::exception& e) {
    std::cerr << e.what() << '\n';return 1;
  }
}
