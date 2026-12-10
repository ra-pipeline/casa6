/* Private parts of functional component */

private:


std::unique_ptr<casacore::LogIO> _log;
std::unique_ptr<casacore::Function<double, double> > _functional;

functional(
	casacore::Polynomial<double>*& function
);

functional(
	casacore::Gaussian1D<double>*& function
);

functional(
	casacore::Gaussian2D<double>*& function
);

functional(
	casacore::PowerLogarithmicPolynomial<double>*& function
);

/*
functional(
	casacore::Function<casacore::Double, casacore::Double>*& function
);
*/

bool _isAttached() const;
