//# tImageFitter.cc:  test the PagedImage class
//# Copyright (C) 1994,1995,1998,1999,2000,2001,2002
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or(at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: casa-feedback@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: $

#include <cmath>
#include <string>
#include <casacore/tables/Tables/TableUtil.h>
#include <imageanalysis/ImageAnalysis/ImageFitter.h>

#include <casa/BasicMath/Math.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/Flux.h>
#include <measures/Measures/MDirection.h>
#include <components/ComponentModels/SpectralModel.h>
#include <components/ComponentModels/ComponentShape.h>
#include <components/ComponentModels/GaussianShape.h>
#include <imageanalysis/ImageAnalysis/ImageExprCalculator.h>
#include <imageanalysis/ImageAnalysis/ImageMetaData.h>
#include <imageanalysis/ImageAnalysis/ImageStatsCalculator.h>
#include <images/Images/FITSImage.h>
#include <images/Images/ImageUtilities.h>
#include <images/Regions/RegionManager.h>
#include <casa/BasicSL/Constants.h>
#include <casa/OS/Directory.h>
#include <casa/namespace.h>
#include <casa/OS/EnvVar.h>

#include <sys/types.h>
#include <unistd.h>

using namespace casa;

void writeTestString(const std::string& test) {
    cout << "\n" << "*** " << test << " ***" << endl;
}

void checkImage(
		const std::string& gotImage, const std::string& expectedImage,
		const std::string& differenceImage
	) {
	cout << "dif im " << differenceImage << endl;
    auto image = ImageFactory::fromFile(gotImage);
    std::string expr = "\"" + gotImage + "\" - \"" + expectedImage + "\"";
    cout << "*** before " << endl;
    ImageExprCalculator<float> calc(expr, differenceImage, true);
    auto x = calc.compute();
    cout << "*** after " << endl;
    cout << "** info " << TableUtil::tableInfo(differenceImage).type();
    cout << "after open" << endl;
    Vector<int> axes(2);
    axes[0] = 0;
    axes[1] = 1;
    Record region;
    Vector<std::string> plotstats(0);
    ImageStatsCalculator<float> statscalc(x, 0, "", false);
    Record stats = statscalc.statistics();
    statscalc.statistics();

    Array<double> minArray = stats.asArrayDouble("min");
    Array<double> maxArray = stats.asArrayDouble("max");

    cout << "minArray " << minArray << endl;
    cout << "maxArray " << maxArray << endl;

    vector<double> min, max;
    minArray.tovector(min);
    maxArray.tovector(max);

    AlwaysAssert(min[0] == 0 && max[0] == 0, AipsError);
}

int main() {
	std::string casapath = EnvironmentVariable::get("CASAPATH");
	if (casapath.empty()) {
		cerr << "CASAPATH env variable not defined. Can't find fixtures. Did you source the casainit.(c)sh file?" << endl;
		return 1;
	}
    pid_t pid = getpid();
    ostringstream os;
    os << "tImageFitter_tmp_" << pid;
    std::string dirName = os.str();
	Directory workdir(dirName);
	workdir.create(true);
  	const double DEGREES_PER_RADIAN = 180/M_PI;
    double arcsecsPerRadian = DEGREES_PER_RADIAN*3600;
    std::string test;
	std::string *parts = new std::string[2];
	split(casapath, parts, 2, std::string(" "));
	std::string datadir = parts[0] + "/data/regression/unittest/imfit/";
	delete [] parts;
    SPCIIF gaussianModel(new FITSImage(datadir + "gaussian_model.fits"));
    SPCIIF noisyImage(new FITSImage(datadir + "gaussian_model_with_noise.fits"));
    SPCIIF stokesImage(new FITSImage(datadir + "imfit_stokes.fits"));
    SPCIIF convolvedModel(new FITSImage(datadir + "gaussian_convolved.fits"));
    SPCIIF jykms(new FITSImage(datadir + "jyperbeamkmpersec.fits"));
    SPCIIF gaussNoPol(new FITSImage(datadir + "gauss_no_pol.fits"));
    SPCIIF twoGauss(new FITSImage(datadir + "two_gaussian_model.fits"));
    SPCIIF multiplane(new FITSImage(datadir + "gauss_multiplane.fits"));
	const Path compTable(dirName + "/myCompList.cl");
	int returnValue = 0;
    try {
       {
            writeTestString(
                "test fitter using all available image pixels with model with no noise"
            );
            ImageFitter<float> fitter(gaussianModel, "", 0, "");
            // test to ensure exception is thrown if convergence is checked for before fit is done
            try {
            	fitter.converged();
            	// should never get there
            	AlwaysAssert(false, AipsError);
            }
            catch (AipsError) {
            	// got here, just continue
            }
            ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;
            compList.getFlux(flux,0);
            // I stokes flux test
            AlwaysAssert(near(flux(0).getValue(), 60318.5801, 1e-4), AipsError);
            // Q stokes flux test
            AlwaysAssert(flux(1).getValue() == 0, AipsError);
            MDirection direction = compList.getRefDirection(0);
            AlwaysAssert(near(direction.getValue().getLong("rad").getValue(), 0.000213318, 1e-5), AipsError);
            AlwaysAssert(near(direction.getValue().getLat("rad").getValue(), 1.939254e-5, 1e-5), AipsError);

            Vector<double> parameters = compList.getShape(0)->parameters();

            double majorAxis = arcsecsPerRadian*parameters(0);
            AlwaysAssert(near(majorAxis, 23.548201, 1e-7), AipsError);

            double minorAxis = arcsecsPerRadian*parameters(1);
            AlwaysAssert(near(minorAxis, 18.838560, 1e-7), AipsError);

            double positionAngle = DEGREES_PER_RADIAN*parameters(2);
            AlwaysAssert(near(positionAngle, 120.0, 1e-7), AipsError);
        }
        {
            writeTestString(
                "test fitter using all available image pixels with model with noise added"
            );
            ImageFitter<float> fitter(noisyImage, "", 0, "");
            ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;
            compList.getFlux(flux,0);
            // I stokes flux test
            cout << flux(0).getValue() << endl;
            AlwaysAssert(near(flux(0).getValue(),  60291.80, 1e-5), AipsError);
            // Q stokes flux test
            AlwaysAssert(flux(1).getValue() == 0, AipsError);
            MDirection direction = compList.getRefDirection(0);
            AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(),  0.000213379, 1e-5), AipsError);
            AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.9358247e-5, 1e-5), AipsError);

            Vector<double> parameters = compList.getShape(0)->parameters();

            double majorAxis = arcsecsPerRadian*parameters(0);
            AlwaysAssert(near(majorAxis, 23.53002154, 1e-7), AipsError);

            double minorAxis = arcsecsPerRadian*parameters(1);
            AlwaysAssert(near(minorAxis, 18.86212502, 1e-7), AipsError);

            double positionAngle = DEGREES_PER_RADIAN*parameters(2);
            AlwaysAssert(nearAbs(positionAngle, 119.881851057, 1e-7), AipsError);
        }
        {
            writeTestString(
                "test fitter using a box region with model with noise added"
            );
            ImageFitter<float> fitter(noisyImage, "", 0, "130,89,170,129");
            ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;
            compList.getFlux(flux,0);
            // I stokes flux test
            AlwaysAssert(near(flux(0).getValue(), 60319.860, 1e-5), AipsError);
            // Q stokes flux test
            AlwaysAssert(flux(1).getValue() == 0, AipsError);
            MDirection direction = compList.getRefDirection(0);
            AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), 0.000213372, 1e-5), AipsError);
            AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.9359058e-5, 1e-5), AipsError);

            Vector<double> parameters = compList.getShape(0)->parameters();

            double majorAxis = arcsecsPerRadian*parameters(0);
            AlwaysAssert(near(majorAxis, 23.545212, 1e-7), AipsError);

            double minorAxis = arcsecsPerRadian*parameters(1);
            AlwaysAssert(near(minorAxis, 18.864505, 1e-7), AipsError);

            double positionAngle = DEGREES_PER_RADIAN*parameters(2);
            AlwaysAssert(nearAbs(positionAngle, 119.81297, 1e-5), AipsError);
        }
        {
        	writeTestString(
        		"test fitter using a region record with model with noise added"
        	);
        	IPosition imShape = noisyImage->shape();
        	Vector<double> blc(imShape.nelements(), 0);
        	Vector<double> trc(imShape.nelements(), 0);
        	Vector<double> inc(imShape.nelements(), 1);
        	Vector<int> dirNums = noisyImage->coordinates().directionAxesNumbers();
        	blc[dirNums[0]] = 130;
        	blc[dirNums[1]] = 89;
        	trc[dirNums[0]] = 170;
        	trc[dirNums[1]] = 129;
        	RegionManager rm;
        	Record *box = rm.box(blc, trc, inc, "abs", false);
        	ImageFitter<float> fitter(noisyImage, "", box);
        	ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);

        	Vector<Quantity> flux;
        	compList.getFlux(flux,0);
        	// I stokes flux test
        	AlwaysAssert(near(flux(0).getValue(), 60319.8604, 1e-5), AipsError);
        	// Q stokes flux test
        	AlwaysAssert(flux(1).getValue() == 0, AipsError);
        	MDirection direction = compList.getRefDirection(0);
        	AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), 0.000213372, 1e-5), AipsError);
        	AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.9359058e-5, 1e-5), AipsError);
        	cout << __FILE__ << " " << __LINE__ << endl;

        	Vector<double> parameters = compList.getShape(0)->parameters();

        	double majorAxis = arcsecsPerRadian*parameters(0);
        	AlwaysAssert(near(majorAxis, 23.545212, 1e-7), AipsError);

        	double minorAxis = arcsecsPerRadian*parameters(1);
        	AlwaysAssert(near(minorAxis, 18.864505, 1e-7), AipsError);

        	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
        	AlwaysAssert(near(positionAngle, 119.81297, 1e-5), AipsError);
        	cout << __FILE__ << " " << __LINE__ << endl;

        }
        {
            cout << "*** test fitter using an includepix (i=0) and excludepix (i=1) range with model with noise" << endl;
                std::string outname = dirName + "/myout.im";
            auto outIm = ImageFactory::fromFITS(
                outname, noisyImage->name(), 0, 0, false, true
            );
                std::string goodMask = "\"" + outname + "\">40";
        	Record r;
            ImageMaskHandler<float> mh(outIm);
            mh.calcmask(goodMask, r, "mymask", true);
        	// it appears this call is explicitly needed even though the previous statement should have made
        	// the new mask the default mask
        	outIm->setDefaultMask("mymask");
            for (unsigned int i=0; i<4; i++) {
                std::string mask;
                std::pair<float, float> includepix, excludepix;
                Vector<SPCIIF> images(4, noisyImage);
                images[3] = outIm;
                ImageFitter<float> fitter(images[i], "", NULL, "", "0", "I", mask);
                switch (i) {
                    case 0:
                        writeTestString("test using includepix range");
                        includepix.first = 40;
                        includepix.second = 121;
                        fitter.setIncludePixelRange(includepix);
                        mask = "";
                        break;
                    case 1:
                        writeTestString("test using excludepix range");
                        excludepix.first = -10;
                        excludepix.second = 40;
                        fitter.setExcludePixelRange(excludepix);
                        mask = "";
                        break;
                    case 2:
                        mask = noisyImage->name(false) + ">40";
                        writeTestString("test using LEL mask " + mask);
                        break;
                    case 3:
                        mask = "";
                        writeTestString("test using pixel mask " + images[i]->name() + "/mymask");
                        break;
                }
                ComponentList compList = fitter.fit().first;
                AlwaysAssert(fitter.converged(0), AipsError);
                Vector<Quantity> flux;
                compList.getFlux(flux,0);
                // I stokes flux test
                AlwaysAssert(near(flux(0).getValue(), 60354.3, 2e-3), AipsError);
                // Q stokes flux test
                AlwaysAssert(flux(1).getValue() == 0, AipsError);
                Vector<double> inc = images[i]->coordinates().directionCoordinate().increment();
                cout << inc << endl;
                cout << images[i]->coordinates().directionCoordinate().worldAxisUnits() << endl;

                MDirection direction = compList.getRefDirection(0);
                AlwaysAssert(
                	nearAbs(
                		direction.getValue().getLong("rad").getValue(),
                		0.000213391, fabs(1e-2*inc[0])
                	),
                	AipsError
                );
                AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.93449e-05, fabs(1e-2*inc[1])), AipsError);

                Vector<double> parameters = compList.getShape(0)->parameters();

                double majorAxis = arcsecsPerRadian*parameters(0);
                AlwaysAssert(near(majorAxis, 23.541712, 1e-3), AipsError);

                double minorAxis = arcsecsPerRadian*parameters(1);
                cout << std::setprecision(20) << minorAxis << endl;

                AlwaysAssert(near(minorAxis, 18.882029, 2e-3), AipsError);

                double positionAngle = DEGREES_PER_RADIAN*parameters(2);
                AlwaysAssert(near(positionAngle, 119.769648, 1e-3), AipsError);
            }
        }
        {
            writeTestString("test writing of residual and mdoel images");
            std::string residImage = dirName + "/residualImage";
            std::string modelImage = dirName + "/modelImage";
            std::string residDiff = dirName + "/residualImage.diff";
            std::string modelDiff = dirName + "/modelImage.diff";
            ImageFitter<float> fitter(
            	noisyImage, "", 0, "100,100,200,200", "0", "I", ""
            );
            fitter.setResidual(residImage);
            fitter.setModel(modelImage);
            fitter.fit();
            AlwaysAssert(fitter.converged(0), AipsError);
            writeTestString("test residual image correctness");
            checkImage(
            	residImage, datadir + "gaussian_model_with_noise_resid.fits",
            	residDiff
            );
            writeTestString("test model image correctness");
            checkImage(
             	modelImage, datadir + "gaussian_model_with_noise_model.fits",
             	modelDiff
            );

            writeTestString("test fit succeeds when model and residual cannot be written");
            residImage = "/residualImage";
            modelImage = "/modelImage";
 
            ImageFitter<float> fitter2(
            	noisyImage, "", 0, "100,100,200,200", "0", "I", ""
            );
            fitter2.setResidual(residImage);
            fitter2.setModel(modelImage);
            fitter2.fit();
            AlwaysAssert(fitter2.converged(0), AipsError);
        }
        {
        	writeTestString("test fitting model gaussian that has been convolved with a beam");
        	ImageFitter<float> fitter(convolvedModel, "", 0, "");
        	ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;
        	compList.getFlux(flux,0);
        	// I stokes flux test
        	AlwaysAssert(near(flux(0).getValue(), 60318.6, 1e-5), AipsError);
        	// Q stokes flux test
        	AlwaysAssert(flux(1).getValue() == 0, AipsError);
        	MDirection direction = compList.getRefDirection(0);
        	AlwaysAssert(near(direction.getValue().getLong("rad").getValue(), 0.000213318, 1e-5), AipsError);
        	AlwaysAssert(near(direction.getValue().getLat("rad").getValue(), 1.939254e-5, 1e-5), AipsError);

        	Vector<double> parameters = compList.getShape(0)->parameters();

        	double majorAxis = arcsecsPerRadian*parameters(0);
        	AlwaysAssert(near(majorAxis, 26.50461508, 1e-7), AipsError);

        	double minorAxis = arcsecsPerRadian*parameters(1);
        	AlwaysAssert(near(minorAxis, 23.99821851, 1e-7), AipsError);

        	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
        	AlwaysAssert(near(positionAngle, 126.3211060, 1e-7), AipsError);

        	Quantity xPosError = compList.getShape(0)->refDirectionErrorLong();
        	AlwaysAssert(near(xPosError.getValue(), 1.62e-7, 1e-2), AipsError);

        	Quantity yPosError = compList.getShape(0)->refDirectionErrorLat();
        	cout << yPosError.getValue() << endl;
        	AlwaysAssert(near(yPosError.getValue(), 1.56e-07, 1e-2), AipsError);

        	Vector<double> compErrors = compList.getShape(0)->errors();
        	cout << std::setprecision(10) << compErrors << endl;
        	AlwaysAssert(near(compErrors[0], 1.94e-12, 1e-2), AipsError);
        	AlwaysAssert(near(compErrors[1], 1.69e-12, 1e-2), AipsError);
        	AlwaysAssert(near(compErrors[2], 1.03e-7, 1e-2), AipsError);

        	GaussianShape *gauss = dynamic_cast<GaussianShape *>(compList.getShape(0)->clone());
        	AlwaysAssert(gauss->majorAxisError().getUnit() == gauss->majorAxis().getUnit(), AipsError);
        	AlwaysAssert(gauss->minorAxisError().getUnit() == gauss->minorAxis().getUnit(), AipsError);
        	AlwaysAssert(gauss->positionAngleError().getUnit() == gauss->positionAngle().getUnit(), AipsError);
        	AlwaysAssert(near(gauss->majorAxisError().getValue(), 4.01e-07, 0.01), AipsError);

        	AlwaysAssert(near(gauss->minorAxisError().getValue(), 3.48e-7, 0.01), AipsError);
        	cout << gauss->positionAngleError().getValue() << endl;
        	AlwaysAssert(near(gauss->positionAngleError().getValue(), 5.90e-6, 0.01), AipsError);
        }
        {
        	writeTestString(
                        std::string("test fitting model gaussian that has been convolved with a beam and fix ")
                        + std::string("the peak intensity to be artificially low")
        	);
            ImageFitter<float> fitter(
            	convolvedModel, "", 0, "", "0", "I", "",
             	datadir + "estimates_convolved.txt"
            );
        	ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;

        	compList.getFlux(flux,0);
        	// I stokes flux test
        	AlwaysAssert(near(flux(0).getValue(), 60082.6, 1e-5), AipsError);
        	// Q stokes flux test
        	AlwaysAssert(flux(1).getValue() == 0, AipsError);
        	MDirection direction = compList.getRefDirection(0);
        	AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), 0.000213318, 1e-5), AipsError);
        	AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.939254e-5, 1e-5), AipsError);

        	Vector<double> parameters = compList.getShape(0)->parameters();

        	double majorAxis = arcsecsPerRadian*parameters(0);
        	AlwaysAssert(near(majorAxis, 28.21859344, 1e-7), AipsError);

        	double minorAxis = arcsecsPerRadian*parameters(1);

        	AlwaysAssert(near(minorAxis, 25.55011520, 1e-7), AipsError);

        	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
        	AlwaysAssert(nearAbs(positionAngle, 126.3211050, 1e-7), AipsError);
        }
        {
         	writeTestString("Fit two gaussians");
            ImageFitter<float> fitter(
             	twoGauss, "", 0, "", "0", "I", "",
              	datadir + "estimates_2gauss.txt"
            );
         	ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;
            MDirection direction;
            Vector<double> parameters;
            AlwaysAssert(compList.nelements() == 2, AipsError);
            Vector<double> expectedFlux(2);
            expectedFlux[0] = 60318.5820312;
            expectedFlux[1] = 112174.6953125;
            Vector<double> expectedLong(2);
            expectedLong[0] = 2.1331802e-04;
            expectedLong[1] = -2.2301344e-04;
            Vector<double> expectedLat(2);
            expectedLat[0] = 1.9392547e-05;
            expectedLat[1] = 4.5572321e-04;
            Vector<double> expectedMajorAxis(2);
            expectedMajorAxis[0] = 23.548201;
            expectedMajorAxis[1] = 46.582182;
            Vector<double> expectedMinorAxis(2);
            expectedMinorAxis[0] = 18.838561;
            expectedMinorAxis[1] = 23.613296;
            Vector<double> expectedPositionAngle(2);
            expectedPositionAngle[0] = 120.0;
            expectedPositionAngle[1] = 140.07385;

            for (unsigned int i = 0; i < compList.nelements(); i++) {
            	compList.getFlux(flux,i);
            	// I stokes flux test
            	AlwaysAssert(near(flux(0).getValue(), expectedFlux[i], 1e-7), AipsError);
            	// Q stokes flux test
            	AlwaysAssert(flux(1).getValue() == 0, AipsError);
            	direction = compList.getRefDirection(i);

            	AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), expectedLong[i], 1e-7), AipsError);
            	AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), expectedLat[i], 1e-7), AipsError);
             	Vector<double> parameters = compList.getShape(i)->parameters();
            	double majorAxis = arcsecsPerRadian*parameters(0);
             	AlwaysAssert(near(majorAxis, expectedMajorAxis[i], 1e-7), AipsError);

             	double minorAxis = arcsecsPerRadian*parameters(1);
             	AlwaysAssert(near(minorAxis, expectedMinorAxis[i], 1e-7), AipsError);

             	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
             	AlwaysAssert(nearAbs(positionAngle, expectedPositionAngle[i], 5e-6), AipsError);
            }
        }
        {
        	writeTestString("Test of nonconvergence");
            ImageFitter<float> fitter(noisyImage, "", 0, "0,0,20,20");
            fitter.fit();
            AlwaysAssert(! fitter.converged(0), AipsError);
        }
        {
        	writeTestString("Test of fitting in a multi-polarization image");
                Vector<std::string> stokes(4);
        	stokes[0] = "I";
        	stokes[1] = "Q";
        	stokes[2] = "U";
        	stokes[3] = "V";

        	Vector<double> expectedFlux(stokes.size());
        	expectedFlux[0] = 133.60641;
        	expectedFlux[1] = 400.81921;
        	expectedFlux[2] = 375.76801;
        	expectedFlux[3] = -1157.92212;

        	Vector<double> expectedRA(stokes.size());
        	expectedRA[0] = 1.2479113396;
        	expectedRA[1] = 1.2479113694;
        	expectedRA[2] = 1.2478908580;
        	expectedRA[3] = 1.2478908284;

        	Vector<double> expectedDec(stokes.size());
        	expectedDec[0] = 0.782579122;
        	expectedDec[1] = 0.782593666;
        	expectedDec[2] = 0.782593687;
        	expectedDec[3] = 0.782579143;

            Vector<double> expectedMajorAxis(stokes.size());
            expectedMajorAxis[0] = 7.992524398;
            expectedMajorAxis[1] = 11.988806751;
            expectedMajorAxis[2] = 8.991589959;
            expectedMajorAxis[3] = 12.987878913;

            Vector<double> expectedMinorAxis(stokes.size());
            expectedMinorAxis[0] = 5.994405977;
            expectedMinorAxis[1] = 5.994395540;
            expectedMinorAxis[2] = 4.995338093;
            expectedMinorAxis[3] = 7.992524265;

            Vector<double> expectedPositionAngle(stokes.size());
            expectedPositionAngle[0] = 40.083248;
            expectedPositionAngle[1] = 160.083213;
            expectedPositionAngle[2] = 50.082442;
            expectedPositionAngle[3] = 135.08243;
            LogIO log;
        	for (unsigned int i=0; i<stokes.size(); i++) {
        		ImageFitter<float> fitter(stokesImage, "", 0, "", "0", stokes[i]);
        		ComponentList compList = fitter.fit().first;
        		AlwaysAssert(fitter.converged(0), AipsError);
        		Vector<Quantity> flux;
        		MDirection direction = compList.getRefDirection(0);
        		compList.getFlux(flux,0);
        		AlwaysAssert(compList.nelements() == 1, AipsError);
        		AlwaysAssert(near(flux(i).getValue(), expectedFlux[i], 1e-5), AipsError);
        		AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), expectedRA[i], 1e-8), AipsError);
        		AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), expectedDec[i], 1e-8), AipsError);
                Vector<double> parameters = compList.getShape(0)->parameters();
                double majorAxis = arcsecsPerRadian*parameters(0);
                AlwaysAssert(near(majorAxis, expectedMajorAxis[i], 1e-7), AipsError);
                double minorAxis = arcsecsPerRadian*parameters(1);
                AlwaysAssert(near(minorAxis, expectedMinorAxis[i], 1e-7), AipsError);
             	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
             	AlwaysAssert(nearAbs(positionAngle, expectedPositionAngle[i], 5e-6), AipsError);
        	}
        }
        {
        	writeTestString("Test of CAS-2318 fix");

            ImageFitter<float> fitter(
            	gaussNoPol, "", 0, "", "0", "", ""
            );
            ComponentList compList = fitter.fit().first;
            // Just the fact that an exception isn't thrown verifies the fix
    		Vector<Quantity> flux;
    		compList.getFlux(flux,0);
    		AlwaysAssert(near(flux(0).getValue(), 394312.65593496, 1e-5), AipsError);
        }
        {
        	writeTestString("test fitting image with units of Jy km/s (CAS-1233");
        	ImageFitter<float> fitter(jykms, "", 0, "");
        	ComponentList compList = fitter.fit().first;
            AlwaysAssert(fitter.converged(0), AipsError);
            Vector<Quantity> flux;

        	compList.getFlux(flux,0);
        	// I stokes flux test
        	AlwaysAssert(near(flux(0).getValue(), 60318.6, 1e-5), AipsError);
        	AlwaysAssert(flux(0).getUnit() == "Jy.km/s", AipsError);
        	// Q stokes flux test
        	AlwaysAssert(flux(1).getValue() == 0, AipsError);

        	Vector<std::complex<double> > fluxErrors = compList.component(0).flux().errors();
        	cout << fluxErrors[0].real() << endl;
        	AlwaysAssert(near(fluxErrors[0].real(), 1.12e-3, 0.01), AipsError);
        	AlwaysAssert(fluxErrors[0].imag() == 0, AipsError);
        	AlwaysAssert(fluxErrors[1].real() == 0, AipsError);
        	AlwaysAssert(fluxErrors[1].imag() == 0, AipsError);

        	MDirection direction = compList.getRefDirection(0);
        	AlwaysAssert(near(direction.getValue().getLong("rad").getValue(), 0.000213318, 1e-5), AipsError);
        	AlwaysAssert(near(direction.getValue().getLat("rad").getValue(), 1.939254e-5, 1e-5), AipsError);

        	Vector<double> parameters = compList.getShape(0)->parameters();

        	double majorAxis = arcsecsPerRadian*parameters(0);
        	AlwaysAssert(near(majorAxis, 26.50461508, 1e-7), AipsError);

        	double minorAxis = arcsecsPerRadian*parameters(1);
        	AlwaysAssert(near(minorAxis, 23.99821851, 1e-7), AipsError);

        	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
        	AlwaysAssert(near(positionAngle, 126.3211060, 1e-7), AipsError);

        	// CAS-2633
        	double refFreq = compList.component(0).spectrum().refFrequency().getValue();
        	AlwaysAssert(near(refFreq, 1.415e9, 1e-7), AipsError);
        }
        {
        	writeTestString("test writing component list (CAS-2595");
        	{
        		ImageFitter<float> fitter(
        			noisyImage, "", 0, "", "0", "I", "",
        			"", "", compTable.absoluteName()
        		);
        		fitter.setWriteControl(ImageFitterResults<float>::WRITE_NO_REPLACE);
        		fitter.fit();
        		ComponentList c1(compTable);
        		AlwaysAssert(c1.nelements() == 1, AipsError);
        	}
        	{
        		ImageFitter<float> fitter(
        			twoGauss, "", 0, "", "0", "I", "",
        			datadir + "estimates_2gauss.txt", "", compTable.absoluteName()
				);
        		fitter.setWriteControl(ImageFitterResults<float>::WRITE_NO_REPLACE);
        		fitter.fit().first;
        		ComponentList c1(compTable);
        		AlwaysAssert(c1.nelements() == 1, AipsError);
			}
        	{
        		ImageFitter<float> fitter(
        			twoGauss, "", 0, "", "0", "I", "", datadir + "estimates_2gauss.txt",
        			"", compTable.absoluteName()
        		);
        		fitter.setWriteControl(ImageFitterResults<float>::OVERWRITE);
        		fitter.fit().first;
        		ComponentList c1(compTable);
        		AlwaysAssert(c1.nelements() == 2, AipsError);
        	}
        }
        {
			writeTestString("Test multiplane fitting");
        	{
				std::string residImage = dirName + "/residualImage_multi";
				std::string modelImage = dirName + "/modelImage_multi";
                        std::string mask = "'" + datadir + "gauss_multiplane.fits'<15";
        		ImageFitter<float> fitter(
        			multiplane, "", 0, "", "0~3", "I", mask,
        			datadir + "estimates_2gauss_multiplane.txt",
        			"", compTable.absoluteName()
        		);
        		fitter.setResidual(residImage);
        		fitter.setModel(modelImage);
        		fitter.setWriteControl(ImageFitterResults<float>::OVERWRITE);
        		fitter.fit();
        		ComponentList c1(compTable);
        		AlwaysAssert(c1.nelements() == 8, AipsError);
        		AlwaysAssert(fitter.converged().size() == 4, AipsError);
        		for (unsigned int i=0; i<fitter.converged().size(); i++) {
        			AlwaysAssert(fitter.converged(i), AipsError);
        			AlwaysAssert(fitter.converged()[i], AipsError);
        		}
        	}
        }
        {
        	writeTestString(
				"test fitting zero-level offset"
        	);
        	for (unsigned int i=0; i<3; i++) {
        		double x = (i == 0) ? -10 : (i == 1) ? 0 : 20;
        		SPIIF scaled(new TempImage<float>(noisyImage->shape(), noisyImage->coordinates()));
        		scaled->put(noisyImage->get() + Array<float>(scaled->shape(), (float) x));
        		scaled->setUnits(noisyImage->units());

        		ImageFitter<float> fitter(
        			scaled, "", 0, "130,89,170,129"
        		);
        		fitter.setZeroLevelEstimate(0, false);
        		ComponentList compList = fitter.fit().first;
        		AlwaysAssert(fitter.converged(0), AipsError);
        		Vector<Quantity> flux;
        		compList.getFlux(flux,0);

        		// I stokes flux test
        		AlwaysAssert(near(flux(0).getValue(), 60498.5586, 1e-5), AipsError);
        		// Q stokes flux test
        		AlwaysAssert(flux(1).getValue() == 0, AipsError);
        		MDirection direction = compList.getRefDirection(0);
        		AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), 0.000213372126, 1e-5), AipsError);
        		AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.93581236e-05, 1e-5), AipsError);
        		Vector<double> parameters = compList.getShape(0)->parameters();

        		double majorAxis = arcsecsPerRadian*parameters(0);
        		AlwaysAssert(near(majorAxis, 23.5743464, 1e-7), AipsError);

        		double minorAxis = arcsecsPerRadian*parameters(1);
        		AlwaysAssert(near(minorAxis, 18.8905131, 1e-7), AipsError);

        		double positionAngle = DEGREES_PER_RADIAN*parameters(2);
        		AlwaysAssert(nearAbs(positionAngle, 119.818744, 1e-5), AipsError);
        		vector<double> zeroLevelSolution, zeroLevelError;
        		fitter.getZeroLevelSolution(zeroLevelSolution, zeroLevelError);
        		AlwaysAssert(nearAbs(zeroLevelSolution[0], x-0.102277, 1e-6), AipsError);
        		AlwaysAssert(nearAbs(zeroLevelError[0], 0.0679272, 1e-6), AipsError);
        	}
        }
        {
         	writeTestString(
 				"test fitting using zero-level offset held constant"
         	);
         	SPIIF scaled(new TempImage<float>(noisyImage->shape(), noisyImage->coordinates()));
         	scaled->put(noisyImage->get() + Array<float>(scaled->shape(), 0.0F));
         	scaled->setUnits(noisyImage->units());

         	ImageFitter<float> fitter(
         		scaled, "", 0, "130,89,170,129"
         	);
         	fitter.setZeroLevelEstimate(-0.102277, true);
         	ComponentList compList = fitter.fit().first;
         	AlwaysAssert(fitter.converged(0), AipsError);
         	Vector<Quantity> flux;
         	compList.getFlux(flux,0);

         	// I stokes flux test
         	AlwaysAssert(near(flux(0).getValue(), 60498.5586, 1e-5), AipsError);
         	// Q stokes flux test
         	AlwaysAssert(flux(1).getValue() == 0, AipsError);
         	MDirection direction = compList.getRefDirection(0);
         	AlwaysAssert(nearAbs(direction.getValue().getLong("rad").getValue(), 0.000213372126, 1e-5), AipsError);
         	AlwaysAssert(nearAbs(direction.getValue().getLat("rad").getValue(), 1.93581236e-05, 1e-5), AipsError);
         	Vector<double> parameters = compList.getShape(0)->parameters();

         	double majorAxis = arcsecsPerRadian*parameters(0);
         	AlwaysAssert(near(majorAxis, 23.5743464, 1e-7), AipsError);

         	double minorAxis = arcsecsPerRadian*parameters(1);
         	AlwaysAssert(near(minorAxis, 18.8905131, 1e-7), AipsError);

         	double positionAngle = DEGREES_PER_RADIAN*parameters(2);
         	AlwaysAssert(nearAbs(positionAngle, 119.818744, 1e-5), AipsError);
         	vector<double> zeroLevelSolution, zeroLevelError;
         	fitter.getZeroLevelSolution(zeroLevelSolution, zeroLevelError);
         	AlwaysAssert(nearAbs(zeroLevelSolution[0], -0.102277, 1e-6), AipsError);
         	AlwaysAssert(zeroLevelError[0] == 0.0, AipsError);
        }
        {
         	writeTestString(
 				"test fitting for channel number other than zero (CAS-3676)"
         	);

         	ImageFitter<float> fitter(
         		multiplane, "", 0, "", "1~3"
         	);
         	ComponentList compList = fitter.fit().first;
         	AlwaysAssert(fitter.converged(0), AipsError);
         	Vector<Quantity> flux;
         	compList.getFlux(flux,0);
         	AlwaysAssert(near(flux(0).getValue(), 757.2717438, 1e-5), AipsError);
         	compList.getFlux(flux,1);
         	AlwaysAssert(near(flux(0).getValue(), 1048.7750351, 1e-5), AipsError);
         	compList.getFlux(flux,2);
         	AlwaysAssert(near(flux(0).getValue(), 2712.41789, 1e-5), AipsError);

        }
        cout << "ok" << endl;
    }
    catch (AipsError x) {
        cerr << "Exception caught: " << x.getMesg() << endl;
        returnValue = 1;
    }
    return returnValue;
}

