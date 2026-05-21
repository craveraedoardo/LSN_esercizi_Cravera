CXX = mpicxx
CXXFLAGS = -O2 -std=c++17 -Wall
EXEC = main.exe
SOURCES = main.cpp random.cpp
OBJECTS = $(SOURCES:.cpp=.o)

all: $(EXEC)

$(EXEC): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^

%.o: %.cpp random.h
	$(CXX) $(CXXFLAGS) -c $< -o $@

run_circle: $(EXEC)
	mpiexec -np 11 ./$(EXEC) circle

run_square: $(EXEC)
	mpiexec -np 11 ./$(EXEC) square

clean:
	rm -f $(OBJECTS) $(EXEC)
