#include <mutex>
#include <future>
#include <chrono>
#include <thread>
#include <iostream>
#include <condition_variable>
#include <functional>
using namespace std;
using namespace std::this_thread; // sleep_for, sleep_until
using namespace std::chrono;      // nanoseconds, system_clock, seconds


class MyRunnable
 {
   private:
      std::function<void()> mF;

   public:       
      template <typename F, typename ... Args>
      MyRunnable (F && f, Args && ... args)
       : mF{ [&f, &args...](){ std::forward<F>(f)(std::forward<Args>(args)...); } }
       { }

      void run ()
       { mF(); }
 };

class ThreadCoordinator
{
public:
  ThreadCoordinator():  RS_mut(),CF_mut(),CFSent_mut(),RS_cv(),CF_cv(),CFSent_cv(),
			eod(false),RS_ready(false),CF_ready(false),CF_Sent(false)
  {};
  ~ThreadCoordinator() {};
  
  void waitForCFReady_or_EoD()
  {
    cerr << "cfready: " << this->CF_ready << endl;
    std::unique_lock<std::mutex> lok(CF_mut);
    CF_cv.wait(lok, [this]{return this->CF_ready||this->eod;});
    //    if (eod) return;
    setCFReady(false);
  }
  void waitForCFSent()
  {
    std::unique_lock<std::mutex> lok(CFSent_mut);
    CFSent_cv.wait(lok, [this]{return this->CF_Sent;});
    setCFSent(false);
  }
  void waitForGridderReady()
  {
    std::unique_lock<std::mutex> lok(RS_mut);
    RS_cv.wait(lok, [this]{return RS_ready;});
    setRSReady(false);
  }

  bool setRSReady(bool val)
  {
    {
      std::lock_guard<std::mutex> k(RS_mut);
      RS_ready = val;
    }
    return RS_ready;
  }
  bool setCFReady(bool val)
  {
    {
      std::lock_guard<std::mutex> k(CF_mut);
      CF_ready = val;
    }
    return CF_ready;
  }
  bool setCFSent(bool val)
  {
    {
      std::lock_guard<std::mutex> k(CFSent_mut);
      CF_Sent = val;
    }
    return CF_Sent;
  }

  bool setEOD(bool val){eod = val; return eod;}
  void notifyCFSent(){CFSent_cv.notify_one();}
  void notifyRSReady(){RS_cv.notify_one();}
  void notifyCFReady(){CF_cv.notify_one();}

  std::mutex RS_mut;
  std::mutex CF_mut;
  std::mutex CFSent_mut;
  std::condition_variable RS_cv;
  std::condition_variable CF_cv;
  std::condition_variable CFSent_cv;
  bool eod=false;
  bool RS_ready=false;
  bool CF_ready=false;
  bool CF_Sent=false;
};

bool prepCFArray(ThreadCoordinator& tc)
{
  // Simulate CF prep on the CPU
  cerr << "prepCFArray();" << endl;
  for (auto i=0;i<5;i++)
    {
      cerr << "CF"<<i <<endl;
      sleep_until(system_clock::now() + milliseconds(1000));
    }
  return tc.setCFReady(true);
}

void set_cf(ThreadCoordinator& tc)
{
  // Simulate set_cf(...);
  cerr << "set_cf();";
  sleep_until(system_clock::now() + milliseconds(2000));
  tc.setCFSent(true);
}



void GriddingEngine(ThreadCoordinator& tc)
{
  while(tc.eod)
    {
      tc.waitForCFReady_or_EoD();  if (tc.eod) return;
      set_cf(tc);
      tc.notifyCFSent();

      cerr << "Gridding..." << endl;

      // Simulate gridding of multiple VBs
      for(auto i=0; i<5; i++)
	{
	  cerr << "G" << i << "|" << endl;
	  sleep_until(system_clock::now() + milliseconds(2000));
	}

      tc.setRSReady(true);
      tc.notifyRSReady();
    }
}

ThreadCoordinator tcoord;
int main(int argc, char *argv[])
{
  // Create the gridding engine thread (worker thread)
  auto workhorse = std::async(&GriddingEngine,std::ref(tcoord));
  prepCFArray(tcoord);

  // Notify that the first CFArray is ready for transfer
  tcoord.notifyCFReady();

  for (auto i=1; i < 5; i++)
    {
      cerr << "M" << i << "!";

      // Prepare CF while gridding is in progress.  This will hold the CFArray in the CPU RAM
      tcoord.waitForCFSent();
      prepCFArray(tcoord);

      // Wait for the current gridding cycle to finish
      tcoord.waitForGridderReady();
      
      // Notify gridder that CFArray is ready
      tcoord.notifyCFReady();
    }

  tcoord.waitForGridderReady();
  // {
  //   std::unique_lock<std::mutex> lok(RS_mut);
  //   RS_cv.wait(lok, []{return RS_ready;});
  //   RS_ready=false;
  //   //cerr << endl << "back to main..." << RS_ready << endl;
  // }

  // Notify that this is EoD.  Worker thread returns.
  tcoord.setEOD(true); // End of data
  tcoord.notifyCFReady();

  // Wait for the worker thread to exit
  workhorse.wait();

  cerr << "done" << endl;
  return EXIT_SUCCESS;
}
