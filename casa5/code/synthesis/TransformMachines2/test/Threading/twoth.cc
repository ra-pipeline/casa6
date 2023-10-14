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

bool prepCFArray()
{
  // Simulate CF prep on the CPU
  cerr << "prepCFArray();" << endl;
  for (auto i=0;i<5;i++)
    {
      cerr << "CF"<<i <<endl;
      sleep_until(system_clock::now() + milliseconds(1000));
    }
  {
    std::lock_guard<std::mutex> k(CF_mut);
    CF_ready = true;
  }
  return CF_ready;
}

void set_cf()
{
  // Simulate set_cf(...);
  cerr << "set_cf();";
  sleep_until(system_clock::now() + milliseconds(2000));
  {
    std::lock_guard<std::mutex> k(CFSent_mut);
    CF_Sent = true;
  }
}

void waitForCFReady_or_EoD()
{
  std::unique_lock<std::mutex> lok(CF_mut);
  CF_cv.wait(lok, []{return CF_ready||eod;});
  if (eod) return;
  CF_ready = false;
}
void waitForCFSent()
{
  std::unique_lock<std::mutex> lok(CFSent_mut);
  CFSent_cv.wait(lok, []{return CF_Sent;});
  CF_Sent=false;
}
void waitForGridderReady()
{
  std::unique_lock<std::mutex> lok(RS_mut);
  RS_cv.wait(lok, []{return RS_ready;});
  RS_ready=false;
}


void GriddingEngine()
{
  while(!eod)
    {
      waitForCFReady_or_EoD();  if (eod) return;
      set_cf();
      CFSent_cv.notify_one();

      cerr << "Gridding..." << endl;

      // Simulate gridding of multiple VBs
      for(auto i=0; i<5; i++)
	{
	  cerr << "G" << i << "|" << endl;
	  sleep_until(system_clock::now() + milliseconds(2000));
	}

      {
        std::lock_guard<std::mutex> k(RS_mut);
        RS_ready=true;
      }

      RS_cv.notify_one();
    }
}

int main(int argc, char *argv[])
{
  // Create the gridding engine thread (worker thread)
  auto workhorse = std::async(&GriddingEngine);
  prepCFArray();

  // Notify that the first CFArray is ready for transfer
  CF_cv.notify_one();

  for (auto i=1; i < 5; i++)
    {
      cerr << "M" << i << "!";

      // Prepare CF while gridding is in progress.  This will hold the CFArray in the CPU RAM
      waitForCFSent();
      prepCFArray();

      // Wait for the current gridding cycle to finish
      waitForGridderReady();

      // Notify gridder that CFArray is ready
      CF_cv.notify_one();
    }

  waitForGridderReady();
  // {
  //   std::unique_lock<std::mutex> lok(RS_mut);
  //   RS_cv.wait(lok, []{return RS_ready;});
  //   RS_ready=false;
  //   //cerr << endl << "back to main..." << RS_ready << endl;
  // }

  // Notify that this is EoD.  Worker thread returns.
  eod=true; // End of data
  CF_cv.notify_one();

  // Wait for the worker thread to exit
  workhorse.wait();

  cerr << "done" << endl;
  return EXIT_SUCCESS;
}
