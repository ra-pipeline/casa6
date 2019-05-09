#include <synthesis/Parallel/Applicator.h>
#include <synthesis/Parallel/Algorithm.h>
#include <synthesis/Parallel/PTransport.h>
#include <casa/Arrays/Vector.h>
#include <casa/BasicSL/Complex.h>
#include <casa/BasicSL/String.h>
#include <casa/iostream.h>

#include <casa/namespace.h>
extern casa::Applicator casa::applicator;

class TestAlgorithm : public casa::Algorithm {
   public :
    TestAlgorithm(bool multiproc): myName(String("Test Algorithm")),
                                   m_multiproc(multiproc){}
     ~TestAlgorithm(){};

      void get();
      void put();
      String &name(){return myName;}
   private :
      Int      one;
      Float    two;
      Double   three;
      Complex  four;
      DComplex five;
      String   six;
      Bool     seven;
      
      Vector<Int>      aOne;
      Vector<Float>    aTwo;
      Vector<Double>   aThree;
      Vector<Complex>  aFour;
      Vector<DComplex> aFive;
      Record           rec;
      void             task();
      String           myName;
    Int m_multiproc;
};

void TestAlgorithm::get(){

      cout << "In TestAlgorithm::get\n";

#ifndef HAVE_MPI
      if (not m_multiproc) {
          cout << "not running in multiprocess mode\n";
          Int algID;
          casa::applicator.get(algID);
          cout << "got algorithm ID: " << algID << '\n';
      }
#endif

      casa::applicator.get(one);
      cout << "got one " << one << endl;
      casa::applicator.get(two);
      cout << "got two " << two << endl;
      casa::applicator.get(three);
      cout << "got three " << three << endl;
      casa::applicator.get(four);
      cout << "got four " << four << endl;
      casa::applicator.get(five);
      cout << "got five " << five << endl;
      casa::applicator.get(six);
      cout << "got six " << six << endl;
      casa::applicator.get(seven);
      cout << "got seven " << seven << endl;

      casa::applicator.get(aOne);
      cout << "got aOne " << endl;
      casa::applicator.get(aTwo);
      cout << "got aTwo " << endl;
      casa::applicator.get(aThree);
      cout << "got aThree " << endl;
      casa::applicator.get(aFour);
      cout << "got aFour " << endl;
      casa::applicator.get(aFive);
      cout << "got aFive " << endl;

      casa::applicator.get(rec);
      cout << "got record: " << rec << endl;


      DComplex val;
      unsigned int ncx = 100;
      for(unsigned int idx=0; idx<ncx; idx++) {
          casa::applicator.get(val);
      }
      cout << "got " << ncx << " complex, last val: " << val << endl;
}

void TestAlgorithm::put(){
      casa::applicator.put(true);
}

void TestAlgorithm::task(){
      cout << "Do work now!" << endl;
}

// This serves at the moment as a basic test on the put/get methods of
// the "transports" defined in code/synthesis/Parallel/
// Not really clear what we want from the Algorithm and Applicator interfaces defined
// in code/synthesis/Parallel/ (May 2019).
//
// To run the test in MPI mode, use mpirun or mpicasa
// make unit_test_tApplicator
// mpirun ./tApplicator
// mpirun -n 32 ./tApplicater
// etc.
int main(Int argc, Char *argv[]){

   TestAlgorithm testMe(casa::applicator.numProcs() > 1);
   casa::applicator.defineAlgorithm(&testMe);
   casa::applicator.init(argc, argv);

   cout << "Number of procs: " << casa::applicator.numProcs() << std::endl;

   if(casa::applicator.isController()){
      Int rank(1);
      casa::applicator.nextAvailProcess(testMe, rank);
      // nextAvailProcess does a put(int)!

      Int      one(1);
      Float    two(2.0f);
      Double   three(3.0);
      Complex  four(4.0,4.0);
      DComplex five(5.0,5.0);
      String   six("Six");
      Bool     seven(true);
      cout << "one " << one << endl;
      cout << "two " << two << endl;
      cout << "three " << three << endl;
      cout << "four " << four << endl;
      cout << "five " << five << endl;
      cout << "six " << six << endl;
      cout << "seven " << seven << endl;

      casa::applicator.put(one);
      casa::applicator.put(two);
      casa::applicator.put(three);
      casa::applicator.put(four);
      casa::applicator.put(five);
      casa::applicator.put(six);
      casa::applicator.put(seven);

      Vector<Int>      aOne(3,one);
      Vector<Float>    aTwo(4,two);
      Vector<Double>   aThree(5,three);
      Vector<Complex>  aFour(6,four);
      Vector<DComplex> aFive(7,five);

      casa::applicator.put(aOne);
      casa::applicator.put(aTwo);
      casa::applicator.put(aThree);
      casa::applicator.put(aFour);
      casa::applicator.put(aFive);

      Record rec;
      rec.define("field_a", "example");
      rec.define("field_b", 3.45);
      rec.define("field_c", aFour);
      Record subrec;
      subrec.define("fs1", true);
      subrec.define("fs2", "bla1 bla2");
      subrec.define("fs3", aOne);
      rec.defineRecord("field_d", subrec);
      casa::applicator.put(rec);

      // TODO: excess puts at the moment - do get it!
      DComplex val(3.4, -5.6);
      for(int idx=0; idx<100; idx++) {
          casa::applicator.put(val);
      }

      casa::applicator.apply(testMe);
      Bool status;
      casa::applicator.get(status);
/*
      Bool allDone;
      applicator.nextProcessDone(testMe, allDone);
*/

      return 0;

   }
   return 0;
}
