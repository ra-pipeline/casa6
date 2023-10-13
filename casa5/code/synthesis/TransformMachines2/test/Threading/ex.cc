#include <iostream>
#include <string>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <future>
#include <vector>

std::mutex m;
std::condition_variable cv;
bool read_ready = false;
bool print_ready = false;

void read_value(std::vector<int> &data)
{
    for (int j = 1; j < 5; j++)
    {
        // Wait until print_value is done with the previous data
        std::unique_lock<std::mutex> lk(m);
        cv.wait(lk, []{return read_ready;});

        std::cout << "read data iteration is " << j << std::endl;

        for (int i = 0; i < 5; i++)
            data.at(i) = i * j;
        print_ready = true;
        read_ready = false;
        lk.unlock();
        cv.notify_one();
    }
}

void print_value(const std::vector<int> &data)
{
    for (int j = 1; j < 5; j++)
    {
        std::lock_guard<std::mutex> lk(m);
        read_ready = true;
	lk.unlock();
        cv.notify_one();
        lk.lock();

        std::cout << "waiting for output data" << std::endl;
        cv.wait(lk, []{return print_ready;});
        for (int i = 0; i < data.size(); i++)
            std::cout << data[i] << std::endl;
        print_ready = false;
    }
}

int main(int argc, char *argv[])
{
  std::vector<int> data;
  auto f1=std::async(&read_value,data);
  auto f2=std::async(&print_value,data);
}
