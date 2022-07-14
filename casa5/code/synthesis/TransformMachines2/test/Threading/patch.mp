diff -u /home/gpuhost002/sanjay/Test/twoth.cc twoth.cc 
--- /home/gpuhost002/sanjay/Test/twoth.cc	2021-09-13 13:35:35.213937095 -0600
+++ twoth.cc	2021-09-13 13:58:02.591422000 -0600
@@ -8,8 +8,10 @@
 using namespace std::this_thread; // sleep_for, sleep_until
 using namespace std::chrono;      // nanoseconds, system_clock, seconds
 
-std::mutex mut;
-std::condition_variable cv;
+std::mutex RS_mut;
+std::mutex CF_mut;
+std::condition_variable RS_cv;
+std::condition_variable CF_cv;
 bool eod=false;
 bool RS_ready=false;
 bool CF_ready=false;
@@ -17,11 +19,13 @@
 bool prepCFArray()
 {
   // Simulate CF prep on the CPU
-  CF_ready = false;
   cerr << "prepCFArray();" << endl;
   for (auto i=0;i<5;i++)
     sleep_until(system_clock::now() + milliseconds(5));
-  CF_ready = true;
+  {
+    std::lock_guard<std::mutex> k(CF_mut);
+    CF_ready = true;
+  }
   return CF_ready;
 }
 
@@ -35,15 +39,16 @@
 {
   while(!eod)
     {
-      std::unique_lock<std::mutex> lok(mut);
-      cv.wait(lok, []{return CF_ready||eod;});
-      if (eod) return;
+      {
+        std::unique_lock<std::mutex> lok(CF_mut);
+        CF_cv.wait(lok, []{return CF_ready||eod;});
+        if (eod) return;
+        CF_ready = false;
+      }
 
       set_cf();
-      
-      cerr << "Gridding..." << endl;
 
-      RS_ready=false;
+      cerr << "Gridding..." << endl;
 
       // Simulate gridding of multiple VBs
       for(auto i=0; i<5; i++)
@@ -52,13 +57,12 @@
 	  sleep_until(system_clock::now() + milliseconds(100));
 	}
 
-      RS_ready=true;
-
-      lok.unlock();
+      {
+        std::lock_guard<std::mutex> k(RS_mut);
+        RS_ready=true;
+      }
 
-      cv.notify_one();
-      // TIMEOUT needed!  Why?
-      sleep_for(milliseconds(10));
+      RS_cv.notify_one();
     }
 }
 
@@ -69,40 +73,35 @@
   prepCFArray();
 
   // Notify that the first CFArray is ready for transfer
-  cv.notify_one();
-  // TIMEOUT needed!  Why?
-  sleep_for(milliseconds(10));
+  CF_cv.notify_one();
 
   for (auto i=1; i < 5; i++)
     {
       cerr << "M" << i << "!";
-      
+
       // Prepare CF while gridding is in progress.  This will hold the CFArray in the CPU RAM
       prepCFArray();
 
       // Wait for the current gridding cycle to finish
       {
-	std::unique_lock<std::mutex> lok(mut);
-	cv.wait(lok, []{return RS_ready;});
+	std::unique_lock<std::mutex> lok(RS_mut);
+	RS_cv.wait(lok, []{return RS_ready;});
+        RS_ready=false;
       }
 
       // Notify gridder that CFArray is ready
-      cv.notify_one();
-      // TIMEOUT needed!  Why?
-      sleep_for(milliseconds(10));
+      CF_cv.notify_one();
     }
 
-  // Wait for the last gridding cycle to finish
-  // TIMEOUT needed!  Why?
-  sleep_for(milliseconds(10));
   {
-    std::unique_lock<std::mutex> lok(mut);
-    cv.wait(lok, []{return RS_ready;});
+    std::unique_lock<std::mutex> lok(RS_mut);
+    RS_cv.wait(lok, []{return RS_ready;});
+    RS_ready=false;
     //cerr << endl << "back to main..." << RS_ready << endl;
   }
 
   eod=true; // End of data
-  cv.notify_one();
+  CF_cv.notify_one();
 
   f.wait();
