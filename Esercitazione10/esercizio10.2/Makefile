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

run: $(EXEC)
	mpiexec -np 11 ./$(EXEC)

clean:
	rm -f $(OBJECTS) $(EXEC)
