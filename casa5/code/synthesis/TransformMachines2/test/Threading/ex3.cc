#include <mutex>
#include <future>
#include <chrono>
#include <thread>
#include <iostream>
#include <condition_variable>
using namespace std;
using namespace std::this_thread; // sleep_for, sleep_until
using namespace std::chrono;      // nanoseconds, system_clock, seconds

 // semaphore class based on C++11 features
 class semaphore {
     private:
         mutex mMutex;
         condition_variable v;
         int mV;
     public:
         semaphore(int v): mV(v){}
         void signal(int count=1){
	   unique_lock<std::mutex> lock(mMutex);
	   mV+=count;
	   //if (mV > 0) mCond.notify_all();
         }
         void wait(int count = 1){
	   unique_lock<std::mutex> lock(mMutex);
             mV-= count;
             // while (mV < 0)
             //     mCond.wait(lock);
         }
 };

template <typename Task>
class TaskThread {
     thread mThread;
     Task *mTask;
     semaphore *mSemStarting, *mSemFinished;
     volatile bool mRunning;
    public:
    TaskThread(Task *task, semaphore *start, semaphore *finish): 
         mTask(task), mRunning(true), 
         mSemStarting(start), mSemFinished(finish),
        mThread(&TaskThread<Task>::psrun){}
    ~TaskThread(){ mThread.join(); }

    void run(){
        do {
             (*mTask)();
             mSemFinished->signal();
             mSemStarting->wait();
        } while (mRunning);
    }

   void finish() { // end the thread after the current loop
         mRunning = false;
   }
private:
    static void psrun(TaskThread<Task> *self){ self->run();}
 };

 // class MyTask {
 //     public:
 //     MyTask(){}
 //    void operator()(){
 //        // some code here
 //     }
 // };

class MyTask {
public:
  MyTask (int n):n_p(n){};
  ~MyTask(){};
  void operator()(){cerr << "Task " << n_p << endl;}
private:
  int n_p;
};

int main(){
  MyTask task1(1);
  MyTask task2(2);
    semaphore start(2), finished(0);
    TaskThread<MyTask> t1(&task1, &start, &finished);
    TaskThread<MyTask> t2(&task2, &start, &finished);
    for (int i = 0; i < 10; i++){
         finished.wait(2);
         start.signal(2);
    }
    t1.finish();
    t2.finish();
}
