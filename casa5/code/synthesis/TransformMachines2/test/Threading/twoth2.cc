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
  ThreadCoordinator():
    RS_mut(), CF_mut(), CFSent_mut(), RS_cv(), CF_cv(), CFSent_cv(),
    eod(false), RS_ready(false), CF_ready(false), CF_Sent(false)
  {}
  ~ThreadCoordinator() {};

  bool waitForCFReady_or_EoD()
  {
    std::unique_lock<std::mutex> lok(CF_mut);
    CF_cv.wait(lok, [this]{return CF_ready||eod;});

    CF_ready = false;
    return eod;
  }
  bool waitForCFSent()
  {
    std::unique_lock<std::mutex> lok(CFSent_mut);
    CFSent_cv.wait(lok, [this]{return CF_Sent;});
    CF_Sent=false;
    return CF_Sent;
  }
  bool waitForGridderReady()
  {
    std::unique_lock<std::mutex> lok(RS_mut);
    RS_cv.wait(lok, [this]{return RS_ready;});
    RS_ready=false;
    return RS_ready;
  }

  void setCFSent(bool val)
  {
    std::lock_guard<std::mutex> k(CFSent_mut);
    CF_Sent=val;
  }
  void setCFReady(bool val)
  {
    std::lock_guard<std::mutex> k(CF_mut);
    CF_ready=val;
  }
  void setRSReady(bool val)
  {
    std::lock_guard<std::mutex> k(RS_mut);
    RS_ready=val;
  }
  void setEoD(bool val)
  {
    eod=val;
  }

  void Notify_CFSent()
  {
    CFSent_cv.notify_one();
  }
  void Notify_RSReady()
  {
      RS_cv.notify_one();
  }
  void Notify_CFReady()
  {
    CF_cv.notify_one();
  }

  bool eod=false;
  bool RS_ready=false;
  bool CF_ready=false;
  bool CF_Sent=false;

private:  
  std::mutex RS_mut;
  std::mutex CF_mut;
  std::mutex CFSent_mut;
  std::condition_variable RS_cv;
  std::condition_variable CF_cv;
  std::condition_variable CFSent_cv;

};

void set_cf(ThreadCoordinator& thcoord)
{
  // Simulate set_cf(...);
  cerr << "set_cf();";
  sleep_until(system_clock::now() + milliseconds(2000));
  thcoord.setCFSent(true);
}

bool prepCFArray(ThreadCoordinator& thcoord)
{
  // Simulate CF prep on the CPU
  cerr << "prepCFArray();" << endl;
  for (auto i=0;i<5;i++)
    {
      cerr << "CF"<<i <<endl;
      sleep_until(system_clock::now() + milliseconds(1000));
    }
  thcoord.setCFReady(true);
  return thcoord.CF_ready;
}

void GriddingEngine(ThreadCoordinator& thcoord)
{
  while(!thcoord.eod)
    {
      if (thcoord.waitForCFReady_or_EoD()) return;
      set_cf(thcoord);
      thcoord.Notify_CFSent();
      ///      thcoord.setCFSent(false);
      
      cerr << "Gridding..." << endl;

      // Simulate gridding of multiple VBs
      for(auto i=0; i<5; i++)
	{
	  cerr << "G" << i << "|" << endl;
	  sleep_until(system_clock::now() + milliseconds(2000));
	}

      thcoord.setRSReady(true);
      thcoord.Notify_RSReady();
    }
}

int main(int argc, char *argv[])
{
  ThreadCoordinator thcoord;

  // Create the gridding engine thread (worker thread)
  auto workhorse = std::async(&GriddingEngine,std::ref(thcoord));
  prepCFArray(thcoord);

  // Notify that the first CFArray is ready for transfer.  This will
  // kick-off send-cf-then-grid in the worker thread.
  thcoord.Notify_CFReady();

  for (auto i=0; i < 5; i++)
    {
      cerr << "M" << i << "!";

      // Wait till the current CF is consumed.
      //Prepare CF while gridding is in progress.  This will hold the CFArray in the CPU RAM
      thcoord.waitForCFSent();
      prepCFArray(thcoord);

      // Wait for the current gridding cycle to finish
      thcoord.waitForGridderReady();

      // Notify gridder that CFArray is ready
      thcoord.Notify_CFReady();
    }

  thcoord.waitForGridderReady();

  // Notify that this is EoD.  Worker thread returns.
  thcoord.eod=true; // End of data
  thcoord.Notify_CFReady();

  // Wait for the worker thread to exit
  workhorse.wait();

  cerr << "done" << endl;
  return EXIT_SUCCESS;
}
